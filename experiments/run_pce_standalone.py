"""
run_pce_standalone.py — Run PCE independently on any star.

Usage:
    python experiments/run_pce_standalone.py TIC_420814525 --baseline 27
    python experiments/run_pce_standalone.py TIC_25155310 --baseline 27 \
        --min-transits 3 --min-depth 0.0002 --n-samples 10000 --seed 42

Fetches stellar parameters (TIC-8 → Gaia fallback, cached locally in
data/cache/ after the first successful fetch), runs the full PCE pipeline
(fetch -> Monte Carlo -> classify -> package), times the run, and writes
a structured JSON result to data/pce_runs/<star_id>.json so it can be
read by a later PCE+TLS comparison script instead of being re-typed by
hand.

Offline / no network reproducibility:
    If data/cache/<star_id>.csv already exists (committed to the repo,
    or produced by a prior successful run), this script uses it and
    needs no network access at all. Pass --force-refetch to bypass the
    cache and hit TIC-8/Gaia again.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import tracemalloc
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from pce import run as run_pce  # noqa: E402


DEFAULT_OUTPUT_DIR = Path(__file__).resolve().parents[1] / "data" / "pce_runs"


def _json_default(obj):
    """Fallback encoder for types Pydantic's model_dump() leaves as-is."""
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.floating, np.integer)):
        return obj.item()
    return str(obj)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Run PCE independently on one star and record its cost.",
    )
    p.add_argument(
        "star_id",
        help='TIC ID, e.g. "TIC_420814525" or "420814525"',
    )
    p.add_argument(
        "--baseline",
        type=float,
        required=True,
        dest="observation_baseline_days",
        help="Observation baseline in days (real per-star value, e.g. 27 for one TESS sector)",
    )
    p.add_argument("--min-transits", type=int, default=2, choices=(2, 3))
    p.add_argument("--min-depth", type=float, default=200e-6, dest="min_transit_depth")
    p.add_argument("--n-samples", type=int, default=10_000, dest="n_mc_samples")
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--force-refetch", action="store_true")
    p.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help="Where to write the JSON result (default: data/pce_runs/)",
    )
    return p.parse_args()


def main() -> None:
    args = parse_args()

    tracemalloc.start()
    t_start = time.perf_counter()

    zone_map = run_pce(
        star_id=args.star_id,
        observation_baseline_days=args.observation_baseline_days,
        min_transits=args.min_transits,
        min_transit_depth=args.min_transit_depth,
        n_mc_samples=args.n_mc_samples,
        seed=args.seed,
        force_refetch=args.force_refetch,
    )

    elapsed_s = time.perf_counter() - t_start
    current_bytes, peak_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()

    result = {
        "star_id": zone_map.star_id,
        "run_params": {
            "observation_baseline_days": args.observation_baseline_days,
            "min_transits": args.min_transits,
            "min_transit_depth": args.min_transit_depth,
            "n_mc_samples": args.n_mc_samples,
            "seed": args.seed,
        },
        "cost": {
            "wall_time_seconds": elapsed_s,
            "peak_memory_bytes": peak_bytes,
            "current_memory_bytes": current_bytes,
        },
        "zone_map": zone_map.model_dump(),
    }

    args.output_dir.mkdir(parents=True, exist_ok=True)
    out_path = args.output_dir / f"{zone_map.star_id}.json"
    out_path.write_text(json.dumps(result, indent=2, default=_json_default))

    print(f"PCE run complete for {zone_map.star_id}")
    print(f"  Wall time   : {elapsed_s:.4f} s")
    print(f"  Peak memory : {peak_bytes / 1024:.1f} KB")
    print(f"  Zone 1 period   : {zone_map.zone1.period_min:.4f} - {zone_map.zone1.period_max:.4f} days")
    print(f"  Zone 1 duration : {zone_map.zone1.duration_min:.4f} - {zone_map.zone1.duration_max:.4f} hr")
    print(f"  Zone 1 depth    : {zone_map.zone1.depth_min:.2e} - {zone_map.zone1.depth_max:.2e}")
    print(f"  Written to  : {out_path}")


if __name__ == "__main__":
    main()