"""
Compare the constant-speed-per-day baseline against the full per-segment
IPOPT optimizer on the same route, overlaid on one plot.

Usage:
    python -m python.compare \
        --gpx gpx/Seg1A-4A.gpx \
        --start "2026-07-13 09:00" \
        --plot results/comparison.png
"""

from __future__ import annotations
import argparse
from datetime import datetime
import numpy as np

from python.params import VehicleParams, RaceParams, ModelFeatures
from python.route import load_gpx, smooth_grade, total_distance_km
from python.weather import synthetic_weather
from python.optimize import run_optimizer, OptimizerResult, SolverStats
from python.schedule import compute_arrival_times, find_day_boundaries, overnight_charge_Wh
from python.constant_speed import solve_constant_speed_plan
from python.plot import plot_comparison


def _run_optimizer_plan(segments, race_start, vehicle, features, max_iter=6000, verbose=False):
    """Mirrors main.py's iterative boundary-update loop; returns (result, race)."""
    charge_per_night = overnight_charge_Wh(vehicle)
    v_iter = np.full(len(segments), vehicle.v_seed_estimate)
    prev_boundaries = None
    result = None
    race = None
    x0 = None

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
        result = run_optimizer(segments, weather, vehicle, race, features=features,
                                max_iter=max_iter, verbose=verbose, x0=x0)
        v_iter = result.v_opt
        x0 = result.x0

    return result, race


def main() -> None:
    parser = argparse.ArgumentParser(description="Compare constant-speed-per-day vs. optimizer")
    parser.add_argument("--gpx",       required=True)
    parser.add_argument("--start",     required=True)
    parser.add_argument("--segment-m", type=float, default=2000.0)
    parser.add_argument("--smooth",    type=int, default=5)
    parser.add_argument("--max-iter",  type=int, default=6000)
    parser.add_argument("--plot",      required=True)
    args = parser.parse_args()

    race_start = datetime.fromisoformat(args.start)

    print(f"Loading route from {args.gpx}...")
    segments = load_gpx(args.gpx, segment_length_m=args.segment_m)
    segments = smooth_grade(segments, window=args.smooth)
    print(f"  {len(segments)} segments, {total_distance_km(segments):.1f} km total")

    vehicle  = VehicleParams()
    features = ModelFeatures()

    print("\nRunning constant-speed-per-day baseline...")
    v_const, sim_const, race_const, boundaries_const, _, veh_const = solve_constant_speed_plan(
        segments, race_start, vehicle, features,
    )
    const_result = OptimizerResult(
        v_opt=v_const, sim=sim_const, seed=None, seed_sim=sim_const,
        stats=SolverStats(success=sim_const.feasible, n_iter=0, return_status="constant-speed-per-day"),
        x0=None,
    )
    print(f"  {sim_const.total_time_s / 3600:.2f} h driving, min SoC {sim_const.min_Eb_Wh:.0f} Wh, "
          f"feasible={sim_const.feasible}")

    print("\nRunning full per-segment optimizer...")
    opt_result, race_opt = _run_optimizer_plan(segments, race_start, vehicle, features, max_iter=args.max_iter)
    sim_opt = opt_result.sim
    print(f"  {sim_opt.total_time_s / 3600:.2f} h driving, min SoC {sim_opt.min_Eb_Wh:.0f} Wh, "
          f"feasible={sim_opt.feasible}")

    print(f"\nTime difference (constant − optimizer): "
          f"{(sim_const.total_time_s - sim_opt.total_time_s) / 60:.1f} min")

    plot_comparison(
        segments,
        [const_result, opt_result],
        ["constant speed/day", "optimizer"],
        veh_const,
        race_opt,
        args.plot,
        title="Constant speed/day vs. optimizer",
    )
    print(f"\nComparison plot written to {args.plot}")


if __name__ == "__main__":
    main()
