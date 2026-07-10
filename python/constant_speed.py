"""
Baseline "constant speed per day" strategy.

Unlike python/optimize.py (per-segment IPOPT optimization), this picks a single
constant cruising speed for each race day — the fastest speed that day can
sustain without violating battery or BMS discharge-current bounds, given the
weather and overnight-charge assumptions from python/main.py. Day boundaries
are updated iteratively from the resulting speeds, same as main.py's outer loop.

Usage:
    python -m python.constant_speed \
        --gpx gpx/Seg1A-4A.gpx \
        --start "2026-07-13 09:00" \
        --output results/plan.json \
        --plot results/plan.png
"""

from __future__ import annotations
import argparse
import json
from dataclasses import replace
from datetime import datetime
import numpy as np
from scipy.optimize import minimize

from python.params import VehicleParams, RaceParams, ModelFeatures
from python.route import load_gpx, smooth_grade, total_distance_km
from python.weather import synthetic_weather
from python.physics import max_speed_from_discharge_limit
from python.optimize import _apply_features, OptimizerResult, SolverStats
from python.simulate import make_arrays, simulate, RouteArrays
from python.schedule import compute_arrival_times, find_day_boundaries, overnight_charge_Wh


def _day_ranges(day_boundaries: list[int], N: int) -> list[tuple[int, int]]:
    """[start, end) segment index range for each race day."""
    starts = [0] + [b + 1 for b in day_boundaries]
    ends   = [b + 1 for b in day_boundaries] + [N]
    return list(zip(starts, ends))


def _slice_arrays(arrays: RouteArrays, s: int, e: int) -> RouteArrays:
    return replace(
        arrays,
        d=arrays.d[s:e], grade=arrays.grade[s:e], heading=arrays.heading[s:e],
        speed_limit=arrays.speed_limit[s:e], GHI=arrays.GHI[s:e],
        wind_speed=arrays.wind_speed[s:e], wind_dir=arrays.wind_dir[s:e],
        N=e - s,
    )


def _feasible(v, segs, wx_list, vehicle, race, arrays):
    sim = simulate(np.full(len(segs), v), segs, wx_list, vehicle, race, arrays=arrays)
    return sim.feasible, sim


def _solve_day_speed(day_segments, day_weather, day_arrays, vehicle, race_day, n_bisect=40):
    """Fastest constant speed this day can sustain within battery + discharge-limit bounds."""
    v_hi_bound = min(
        vehicle.v_max,
        min(max_speed_from_discharge_limit(seg, wx, vehicle)
            for seg, wx in zip(day_segments, day_weather)),
    )
    v_hi_bound = max(v_hi_bound, vehicle.v_min)

    feas_lo, sim_lo = _feasible(vehicle.v_min, day_segments, day_weather, vehicle, race_day, day_arrays)
    if not feas_lo:
        return vehicle.v_min, sim_lo   # infeasible even at minimum speed — best available

    feas_hi, sim_hi = _feasible(v_hi_bound, day_segments, day_weather, vehicle, race_day, day_arrays)
    if feas_hi:
        return v_hi_bound, sim_hi

    lo, hi = vehicle.v_min, v_hi_bound
    best_v, best_sim = lo, sim_lo
    for _ in range(n_bisect):
        mid = 0.5 * (lo + hi)
        feas_mid, sim_mid = _feasible(mid, day_segments, day_weather, vehicle, race_day, day_arrays)
        if feas_mid:
            lo, best_v, best_sim = mid, mid, sim_mid
        else:
            hi = mid
    return best_v, best_sim


def _v_hi_bounds_per_day(segments, weather, vehicle, ranges):
    """Per-day upper speed bound from the regulatory max and the BMS discharge-current limit."""
    bounds = []
    for s, e in ranges:
        hi = min(
            vehicle.v_max,
            min(max_speed_from_discharge_limit(seg, wx, vehicle)
                for seg, wx in zip(segments[s:e], weather[s:e])),
        )
        bounds.append(max(hi, vehicle.v_min))
    return bounds


def _greedy_day_speeds(segments, weather, arrays, vehicle, race, ranges, charge_per_night):
    """
    Sequential per-day fastest-feasible speeds (the original greedy heuristic).
    Guaranteed feasible if any per-day-constant-speed solution is feasible at all —
    used only as a warm start / safety-net fallback for the joint solve below.
    """
    v_days = np.empty(len(ranges))
    Eb_start_day = race.Eb_start
    for d, (s, e) in enumerate(ranges):
        is_last = d == len(ranges) - 1
        race_day = RaceParams(
            Eb_start=Eb_start_day,
            Eb_finish_min=(race.Eb_finish_min if is_last else vehicle.Eb_min),
        )
        v_day, sim_day = _solve_day_speed(
            segments[s:e], weather[s:e], _slice_arrays(arrays, s, e), vehicle, race_day,
        )
        v_days[d] = v_day
        Eb_start_day = float(sim_day.Eb[-1])
        if not is_last:
            Eb_start_day = float(np.clip(Eb_start_day + charge_per_night, 0.0, vehicle.Eb_max))
    return v_days


def _solve_days_joint(segments, weather, arrays, vehicle, race, ranges, v0_days):
    """
    Jointly solve for all per-day constant speeds at once — minimize total time
    subject to the whole-route battery trajectory (with overnight charging)
    staying feasible. Unlike solving each day in sequence, this lets an early
    day trade speed for a later day's benefit, since both are decided together.
    """
    N = len(segments)
    d = arrays.d

    def broadcast(v_days):
        v_full = np.empty(N)
        for v, (s, e) in zip(v_days, ranges):
            v_full[s:e] = v
        return v_full

    def total_time(v_days):
        return float(np.sum(d / broadcast(v_days)))

    def eb_margin(v_days):
        sim = simulate(broadcast(v_days), segments, weather, vehicle, race, arrays=arrays)
        return np.concatenate([sim.Eb - vehicle.Eb_min, [sim.Eb[-1] - race.Eb_finish_min]])

    def margin(sim):
        """Worst constraint violation (negative) or slack (positive) across everything checked."""
        return min(sim.min_Eb_Wh - vehicle.Eb_min, sim.Eb[-1] - race.Eb_finish_min)

    v_hi = _v_hi_bounds_per_day(segments, weather, vehicle, ranges)
    bounds = [(vehicle.v_min, hi) for hi in v_hi]
    v0 = np.clip(v0_days, vehicle.v_min, v_hi)

    res = minimize(
        total_time, v0, method="SLSQP", bounds=bounds,
        constraints=[{"type": "ineq", "fun": eb_margin}],
        options={"maxiter": 200, "ftol": 1e-9},
    )

    sim_res = simulate(broadcast(res.x), segments, weather, vehicle, race, arrays=arrays)
    ok_res  = sim_res.feasible

    sim_v0 = simulate(broadcast(v0), segments, weather, vehicle, race, arrays=arrays)
    ok_v0  = sim_v0.feasible

    if ok_res and (not ok_v0 or total_time(res.x) <= total_time(v0)):
        return broadcast(res.x), sim_res
    if ok_v0:
        # SLSQP couldn't improve on (or broke) the warm start — keep the warm start.
        return broadcast(v0), sim_v0
    # Neither candidate is fully feasible (can happen if the warm start itself was
    # inconsistent, e.g. built ignoring cross-day kinetic transitions) — return
    # whichever is least infeasible rather than silently trusting the warm start.
    return (broadcast(res.x), sim_res) if margin(sim_res) >= margin(sim_v0) else (broadcast(v0), sim_v0)


def solve_constant_speed_plan(segments, race_start, vehicle, features):
    """
    Returns (v_per_segment, sim, race, day_boundaries, weather, vehicle_effective).

    v_per_segment is piecewise-constant: one speed value per race day, broadcast
    across that day's segments. All days' speeds are solved jointly (not greedily
    day-by-day) so an early day can sacrifice speed for a later day's benefit.
    """
    charge_per_night = overnight_charge_Wh(vehicle)
    v_iter = np.full(len(segments), vehicle.v_seed_estimate)
    prev_boundaries = None
    weather = race = arrays = veh = sim = v_day_full = day_boundaries = None

    for _ in range(5):
        arrivals = compute_arrival_times(segments, race_start, v_iter)
        day_boundaries = find_day_boundaries(arrivals)
        if day_boundaries == prev_boundaries:
            break
        prev_boundaries = day_boundaries

        weather = synthetic_weather(segments, race_start, vehicle.v_seed_estimate, arrival_times=arrivals)
        race = RaceParams(
            Eb_start=vehicle.Eb_max,
            overnight_segment_indices=day_boundaries,
            overnight_charge_Wh=[charge_per_night] * len(day_boundaries),
        )
        arrays, veh = _apply_features(make_arrays(segments, weather), vehicle, features)

        ranges = _day_ranges(day_boundaries, len(segments))
        v0_days = _greedy_day_speeds(segments, weather, arrays, veh, race, ranges, charge_per_night)
        v_day_full, sim = _solve_days_joint(segments, weather, arrays, veh, race, ranges, v0_days)

        v_iter = v_day_full

    return v_day_full, sim, race, day_boundaries, weather, veh


def solve_constant_speed_whole_route(segments, race_start, vehicle, features):
    """
    Single constant speed for the entire race (every day), respecting overnight
    charging at the same day boundaries as solve_constant_speed_plan — just with
    one speed value shared across every segment instead of one per day.

    Returns (v_per_segment, sim, race, day_boundaries, weather, vehicle_effective).
    """
    charge_per_night = overnight_charge_Wh(vehicle)
    v_iter = np.full(len(segments), vehicle.v_seed_estimate)
    prev_boundaries = None
    weather = race = arrays = veh = sim = v_const = day_boundaries = None

    for _ in range(5):
        arrivals = compute_arrival_times(segments, race_start, v_iter)
        day_boundaries = find_day_boundaries(arrivals)
        if day_boundaries == prev_boundaries:
            break
        prev_boundaries = day_boundaries

        weather = synthetic_weather(segments, race_start, vehicle.v_seed_estimate, arrival_times=arrivals)
        race = RaceParams(
            Eb_start=vehicle.Eb_max,
            overnight_segment_indices=day_boundaries,
            overnight_charge_Wh=[charge_per_night] * len(day_boundaries),
        )
        arrays, veh = _apply_features(make_arrays(segments, weather), vehicle, features)

        v_const, sim = _solve_day_speed(segments, weather, arrays, veh, race)
        v_iter = np.full(len(segments), v_const)

    return np.full(len(segments), v_const), sim, race, day_boundaries, weather, veh


def main() -> None:
    parser = argparse.ArgumentParser(description="Constant-speed-per-day baseline strategy")
    parser.add_argument("--gpx",       required=True, help="Path to route GPX file")
    parser.add_argument("--start",     required=True, help="Race start datetime, 'YYYY-MM-DD HH:MM'")
    parser.add_argument("--segment-m", type=float, default=2000.0)
    parser.add_argument("--smooth",    type=int, default=5)
    parser.add_argument("--mode",      choices=["day", "whole"], default="day",
                        help="'day': fastest sustainable speed per race day (default). "
                             "'whole': one speed for the entire race.")
    parser.add_argument("--output",    default=None, help="Write result JSON to this path")
    parser.add_argument("--plot",      default=None, help="Save a velocity + battery plot (PNG) to this path")
    args = parser.parse_args()

    race_start = datetime.fromisoformat(args.start)

    print(f"Loading route from {args.gpx}...")
    segments = load_gpx(args.gpx, segment_length_m=args.segment_m)
    segments = smooth_grade(segments, window=args.smooth)
    print(f"  {len(segments)} segments, {total_distance_km(segments):.1f} km total")

    vehicle  = VehicleParams()
    features = ModelFeatures()

    if args.mode == "day":
        v_day_full, sim, race, day_boundaries, weather, veh = solve_constant_speed_plan(
            segments, race_start, vehicle, features,
        )
    else:
        v_day_full, sim, race, day_boundaries, weather, veh = solve_constant_speed_whole_route(
            segments, race_start, vehicle, features,
        )
    ranges = _day_ranges(day_boundaries, len(segments))
    n_days = len(ranges)

    print()
    print("=" * 50)
    print(f"CONSTANT-SPEED-PER-{args.mode.upper()} RESULT")
    print("=" * 50)
    for d, (s, e) in enumerate(ranges):
        print(f"  Day {d + 1}: {v_day_full[s] * 3.6:5.1f} km/h over segments {s}-{e - 1}")
    print()
    print(f"  Total driving time: {sim.total_time_s / 3600:.2f} h")
    print(f"  Min battery:        {sim.min_Eb_Wh:.0f} Wh  (floor: {vehicle.Eb_min:.0f} Wh)")
    print(f"  Finish battery:     {sim.Eb[-1]:.0f} Wh")
    print(f"  Feasible:           {sim.feasible}")
    print("=" * 50)

    if args.output:
        out = {
            "total_time_h":   sim.total_time_s / 3600,
            "feasible":       sim.feasible,
            "day_speeds_kmh": [float(v_day_full[s] * 3.6) for s, _ in ranges],
            "segments": [
                {
                    "index":       seg.index,
                    "lat":         seg.lat,
                    "lon":         seg.lon,
                    "distance_m":  seg.distance_m,
                    "grade":       seg.grade,
                    "day_of_race": next((d for d, b in enumerate(day_boundaries) if i <= b), n_days - 1) + 1,
                    "v_kmh":       float(v_day_full[i] * 3.6),
                    "Eb_Wh":       float(sim.Eb[i]),
                    "t_cum_s":     float(sim.t_cum[i]),
                }
                for i, seg in enumerate(segments)
            ],
        }
        with open(args.output, "w") as f:
            json.dump(out, f, indent=2)
        print(f"\nResult written to {args.output}")

    if args.plot:
        from python.plot import plot_result
        result = OptimizerResult(
            v_opt=v_day_full, sim=sim, seed=None, seed_sim=sim,
            stats=SolverStats(success=sim.feasible, n_iter=0, return_status="constant-speed-per-day"),
            x0=None,
        )
        plot_result(segments, result, veh, race, args.plot,
                    title="Constant speed per day", show_seed=False)
        print(f"Plot written to {args.plot}")


if __name__ == "__main__":
    main()
