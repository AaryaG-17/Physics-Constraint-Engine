"""
fetch_lightcurve.py — Download ONE TESS sector for a star and flatten it.

Run with the TLS venv (needs lightkurve and wotan):
    .venv-tls/bin/python experiments/fetch_lightcurve.py TIC_36734222 [--sector 9]

What it does:
  1. Searches MAST for the star's SPOC 2-minute light curves.
  2. Picks one sector (the lowest-numbered one unless --sector is given).
  3. Saves the raw light curve:      TIC_<id>_sector<NN>_spoc120s.fits
  4. Flattens it (removes slow brightness drifts, keeps short dips) and saves
                                     TIC_<id>_sector<NN>_spoc120s_flat.fits
  5. Writes a JSON record of the settings used, with the numbers a later
     step needs (data length, point counts).

Flattening: wotan "biweight" with a sliding window. Window length is an
ASSUMPTION to cite before publication: Hippke et al. 2019, AJ 158, 143 (the
wotan paper) recommend a window of about 3x the longest transit duration.
PCE's Zone 1 duration reaches about 6 hr for Sun-like stars, so the 1.0 day
default is comfortably longer. Tested on synthetic transits (see
tests/unit/test_fetch_lightcurve.py): it keeps the full depth, where
lightkurve's default 101-cadence window (3.4 hr) erases most of a 3 hr dip.

Bad input is a hard error: unknown star, no SPOC data, or a requested sector
that doesn't exist.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUT_DIR = ROOT / "data" / "real_lightcurves"
DEFAULT_WINDOW_DAYS = 1.0
DEFAULT_BREAK_TOLERANCE_DAYS = 0.5
UPPER_CLIP_SIGMA = 3.0  # drop bright flares; never clip dips
FLATTEN_METHOD = "biweight"


# ---------------------------------------------------------------------------
# Pure helpers (no lightkurve needed)
# ---------------------------------------------------------------------------

def normalise_tic(star_id) -> str:
    """'TIC_25155310', 'TIC 25155310', '25155310' -> '25155310'."""
    m = re.fullmatch(r"(?:TIC)?[\s_-]*(\d+)", str(star_id).strip().upper())
    if not m:
        raise ValueError(f"Not a TIC ID: {star_id!r}. Use e.g. TIC_25155310 or 25155310.")
    return m.group(1)


def sectors_from_labels(labels) -> list[int]:
    """Parse sector numbers from MAST labels such as 'TESS Sector 09'."""
    out = []
    for lab in labels:
        m = re.search(r"Sector\s+(\d+)", str(lab))
        if not m:
            raise ValueError(f"Cannot read a sector number from search label {lab!r}")
        out.append(int(m.group(1)))
    return out


def choose_sector(available: list[int], requested: int | None = None) -> int:
    if not available:
        raise ValueError("No sectors available for this star.")
    if requested is None:
        return min(available)
    if requested not in available:
        raise ValueError(
            f"Sector {requested} not available for this star. Available: {sorted(set(available))}"
        )
    return requested


def file_stem(tic: str, sector: int) -> str:
    return f"TIC_{tic}_sector{sector:02d}_spoc120s"


def flatten_flux(time, flux, flux_err, window_days=DEFAULT_WINDOW_DAYS,
                 break_tolerance_days=DEFAULT_BREAK_TOLERANCE_DAYS,
                 upper_sigma=UPPER_CLIP_SIGMA):
    """Remove slow drifts with a biweight filter, keep short dips.

    Returns (time, flat_flux, flat_flux_err, info). Points the filter cannot
    evaluate, and bright flare outliers (more than `upper_sigma` above 1),
    are dropped and counted in `info`.
    """
    from wotan import flatten

    time = np.asarray(time, dtype=float)
    flux = np.asarray(flux, dtype=float)
    flux_err = np.asarray(flux_err, dtype=float)
    flat, trend = flatten(time, flux, method=FLATTEN_METHOD, window_length=window_days,
                          break_tolerance=break_tolerance_days, return_trend=True)
    ok = np.isfinite(flat) & np.isfinite(trend) & (trend > 0)
    n_unusable = int((~ok).sum())
    if not ok.any():
        raise ValueError("Flattening produced no usable points.")

    sigma = 1.4826 * np.median(np.abs(flat[ok] - np.median(flat[ok])))
    flare = ok & (flat > 1.0 + upper_sigma * sigma)
    n_flares = int(flare.sum())
    keep = ok & ~flare
    return (time[keep], flat[keep], flux_err[keep] / trend[keep],
            {"points_unusable": n_unusable, "flare_points_removed": n_flares,
             "robust_scatter": float(sigma)})


def build_flat_lightcurve(time, flux, flux_err, tic: str, sector: int):
    """Wrap flattened arrays in a lightkurve LightCurve that lk.read() can read back.

    lk.read() (used by run_tls_standalone.py) rejects a FITS file with no
    MISSION/TELESCOP labels, so these are set to TESS.
    """
    import lightkurve as lk

    return lk.LightCurve(time=time, flux=flux, flux_err=flux_err,
                         meta={"MISSION": "TESS", "TELESCOP": "TESS",
                               "TICID": int(tic), "SECTOR": int(sector)})


# ---------------------------------------------------------------------------
# Download + save
# ---------------------------------------------------------------------------

def fetch(star_id, sector, window_days, break_tolerance_days, out_dir: Path,
          download_dir: Path | None = None) -> dict:
    import lightkurve as lk

    tic = normalise_tic(star_id)
    found = lk.search_lightcurve(f"TIC {tic}", mission="TESS", author="SPOC", exptime=120)
    if len(found) == 0:
        raise ValueError(f"No SPOC 2-minute TESS light curves found for TIC {tic}.")
    sectors = sectors_from_labels(found.table["mission"])
    chosen = choose_sector(sectors, sector)
    row = sectors.index(chosen)

    kwargs = {"download_dir": str(download_dir)} if download_dir is not None else {}
    raw = found[row].download(quality_bitmask="default", **kwargs)
    if raw is None:
        raise ValueError(f"Download failed for TIC {tic} sector {chosen}.")
    raw = raw.remove_nans().normalize()
    if raw.flux_err is None:
        raise ValueError("Light curve has no flux_err column; TLS needs it.")

    t, f, e, info = flatten_flux(raw.time.value, raw.flux.value, raw.flux_err.value,
                                 window_days, break_tolerance_days)
    flat = build_flat_lightcurve(t, f, e, tic, chosen)

    out_dir.mkdir(parents=True, exist_ok=True)
    stem = file_stem(tic, chosen)
    raw_path = out_dir / f"{stem}.fits"
    flat_path = out_dir / f"{stem}_flat.fits"
    raw.to_fits(str(raw_path), overwrite=True)
    flat.to_fits(str(flat_path), overwrite=True)

    return {
        "star_id": f"TIC_{tic}",
        "sector": chosen,
        "sectors_available": sorted(sectors),
        "raw_path": str(raw_path),
        "flat_path": str(flat_path),
        "n_points_raw": int(len(raw)),
        "n_points_flat": int(len(flat)),
        "baseline_days": float(t.max() - t.min()),
        "flatten": {"method": FLATTEN_METHOD, "window_days": window_days,
                    "break_tolerance_days": break_tolerance_days,
                    "upper_clip_sigma": UPPER_CLIP_SIGMA, **info},
    }


def parse_args(argv=None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Download and flatten one TESS sector.")
    p.add_argument("star_id", help='TIC ID, e.g. "TIC_36734222" or "36734222"')
    p.add_argument("--sector", type=int, default=None,
                   help="TESS sector number (default: lowest available)")
    p.add_argument("--flatten-window-days", type=float, default=DEFAULT_WINDOW_DAYS)
    p.add_argument("--break-tolerance-days", type=float, default=DEFAULT_BREAK_TOLERANCE_DAYS)
    p.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    p.add_argument("--download-dir", type=Path, default=None,
                   help="Where lightkurve keeps its own copy of the download "
                        "(default: lightkurve's cache in your home folder)")
    p.add_argument("--result-json", type=Path, default=None,
                   help="Where to write the JSON record (default: next to the flat file)")
    return p.parse_args(argv)


def main(argv=None) -> int:
    args = parse_args(argv)
    result = fetch(args.star_id, args.sector, args.flatten_window_days,
                   args.break_tolerance_days, args.out_dir, args.download_dir)
    path = args.result_json or Path(result["flat_path"]).with_suffix(".json")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result, indent=2))
    print(f"{result['star_id']} sector {result['sector']} "
          f"(available: {result['sectors_available']})")
    print(f"  {result['n_points_flat']} points, {result['baseline_days']:.2f} days")
    print(f"  Flat file  : {result['flat_path']}")
    print(f"  Record     : {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
