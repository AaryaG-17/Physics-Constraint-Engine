"""
run_tls_standalone.py — Run TLS independently on one star (no PCE bounds).

This is the unconstrained baseline for comparison against a PCE-bounded
TLS run. It uses the SAME stellar parameters PCE uses (fetched from the
shared cache), so the two runs differ only in whether PCE bounds were
applied.

Usage:
    python experiments/run_tls_standalone.py TIC_25155310 \
        --lightcurve data/real_lightcurves/TIC_25155310_sector##_spoc120s_flat.fits

Light curve requirements:
    A FITS file readable by lightkurve with 'time', 'flux', and 'flux_err'
    columns. Use the flattened (_flat) file if you have one.

Cost measured (TLS search only, not light-curve loading):
    wall_time_seconds   time.perf_counter() around model.power()
    peak_memory_bytes   tracemalloc peak (Python-side allocations)
    peak_rss_bytes      process peak resident memory (covers numba/C
                        allocations that tracemalloc does not see)

Output: data/tls_runs/<star_id>.json
"""

from __future__ import annotations

import argparse
import json
import resource
import sys
import time
import tracemalloc
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from pce.fetcher import fetch_stellar_params  # noqa: E402

DEFAULT_OUTPUT_DIR = ROOT / "data" / "tls_runs"


def _to_python(value):
    """Convert numpy scalars/arrays so they can be written to JSON."""
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (np.floating, np.integer)):
        return value.item()
    return value


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Run TLS independently (unconstrained) on one star's light curve.",
    )
    p.add_argument("star_id", help='TIC ID, e.g. "TIC_25155310"')
    p.add_argument(
        "--lightcurve",
        type=Path,
        required=True,
        help="FITS light curve with time, flux, flux_err columns",
    )
    p.add_argument(
        "--min-transits",
        type=int,
        default=2,
        help="n_transits_min passed to TLS (match the PCE run for a fair comparison)",
    )
    p.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help="Where to write the JSON result (default: data/tls_runs/)",
    )
    return p.parse_args()


def load_light_curve(path: Path):
    """Load time, flux, flux_err from a lightkurve-readable FITS file."""
    import lightkurve as lk

    lc = lk.read(path).remove_nans()
    if lc.flux_err is None:
        raise ValueError(f"{path} has no flux_err column; TLS needs it for weighting.")
    time_arr = np.asarray(lc.time.value, dtype=float)
    flux_arr = np.asarray(lc.flux.value, dtype=float)
    flux_err_arr = np.asarray(lc.flux_err.value, dtype=float)
    return time_arr, flux_arr, flux_err_arr


def build_stellar_inputs(star_id: str) -> dict:
    """
    Stellar params for TLS, taken from the same PCE stellar-parameter source.
    R_star_min/max and M_star_min/max are the catalog uncertainties, so TLS's
    own stellar-radius/mass limits match what PCE assumed.
    """
    sp = fetch_stellar_params(star_id)
    r = float(sp.radius.value)
    m = float(sp.mass.value)
    return {
        "R_star": r,
        "R_star_min": r - float(sp.radius_err_lo.value),
        "R_star_max": r + float(sp.radius_err_hi.value),
        "M_star": m,
        "M_star_min": m - float(sp.mass_err_lo.value),
        "M_star_max": m + float(sp.mass_err_hi.value),
    }


def main() -> None:
    from transitleastsquares import transitleastsquares

    args = parse_args()

    t, y, dy = load_light_curve(args.lightcurve)
    stellar = build_stellar_inputs(args.star_id)
    baseline_days = float(t.max() - t.min())

    # Untimed warm-up: the first power() call JIT-compiles TLS's numba code
    # (~50 s once per machine). Run a tiny search first so the timed run
    # measures the search, not the compilation.
    warm = slice(0, min(len(t), 500))
    transitleastsquares(t[warm], y[warm], dy[warm]).power(
        period_min=1.0, period_max=1.5, show_progress_bar=False,
        n_transits_min=args.min_transits, **stellar,
    )

    model = transitleastsquares(t, y, dy)

    tracemalloc.start()
    t_start = time.perf_counter()

    results = model.power(
        n_transits_min=args.min_transits,
        show_progress_bar=False,
        **stellar,
    )

    elapsed_s = time.perf_counter() - t_start
    _, peak_py_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    # ru_maxrss is in KB on Linux
    peak_rss_bytes = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024

    result = {
        "star_id": args.star_id,
        "lightcurve": str(args.lightcurve),
        "run_params": {
            "mode": "unconstrained",
            "n_transits_min": args.min_transits,
            "observation_baseline_days": baseline_days,
            "n_points": int(len(t)),
            **stellar,
        },
        "cost": {
            "wall_time_seconds": elapsed_s,
            "peak_memory_bytes": peak_py_bytes,
            "peak_rss_bytes": peak_rss_bytes,
            "period_grid_size": int(len(results.periods)),
        },
        "best_fit": {
            "period": _to_python(results.period),
            "period_uncertainty": _to_python(results.period_uncertainty),
            "T0": _to_python(results.T0),
            "duration_days": _to_python(results.duration),
            "depth": _to_python(results.depth),
            "SDE": _to_python(results.SDE),
            "snr": _to_python(results.snr),
            "transit_count": _to_python(results.transit_count),
            "FAP": _to_python(results.FAP),
            "odd_even_mismatch": _to_python(results.odd_even_mismatch),
        },
        "periods": _to_python(results.periods),
    }

    args.output_dir.mkdir(parents=True, exist_ok=True)
    out_path = args.output_dir / f"{args.star_id}.json"
    out_path.write_text(json.dumps(result, indent=2, default=_to_python))

    print(f"TLS (unconstrained) run complete for {args.star_id}")
    print(f"  Wall time      : {elapsed_s:.2f} s")
    print(f"  Peak memory    : {peak_py_bytes / 1024:.1f} KB (Python)")
    print(f"  Peak RSS       : {peak_rss_bytes / 1024 / 1024:.1f} MB (process)")
    print(f"  Period grid    : {len(results.periods)} trial periods")
    print(f"  Best period    : {results.period:.5f} d   SDE={results.SDE:.2f}   SNR={results.snr:.2f}")
    print(f"  Written to     : {out_path}")


if __name__ == "__main__":
    main()