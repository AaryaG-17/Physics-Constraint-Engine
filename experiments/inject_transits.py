"""
inject_transits.py — Add fake planets to a real, quiet light curve.

Point it at ONE flattened light curve file. It works out the rest itself:

    .venv-tls/bin/python experiments/inject_transits.py \
        data/real_lightcurves/TIC_4328_sector38_spoc120s_flat.fits

What it does:
  1. Reads the star ID and sector from the file name (the name that
     fetch_lightcurve.py writes).
  2. Refuses to run unless data/runs_log.csv shows that run_star.py already
     ran on this star and sector and TLS found NO significant signal
     ("inconclusive"). A star with a real planet would mix real dips with
     fake ones.
  3. Runs PCE (in the PCE venv) to get the star's mass, radius and PCE zones.
  4. Draws fake planets from the star's own mass and radius, in two groups:
       physical    a planet that real physics allows around this star
       unphysical  a planet that real physics does not allow:
                     deep  - a dip far deeper than any planet can make
                     long  - a dip much longer than any orbit at that period
                             could produce around this star
  5. Multiplies each fake transit into the real light curve (so the real
     noise stays) and saves one FITS file per fake planet.
  6. Writes manifest.csv (one row per fake planet, with every number used),
     settings.json (everything needed to repeat the run) and pce_zones.json.

The "physical" planets are built from physics alone (Kepler's third law with
the star's mass and radius). They are NOT chosen to fit PCE's zones. Whether
PCE's zones contain them is what the later scoring step tests.

Output folder: data/injections/<star_id>_sector<NN>/

Assumptions (no published source checked yet; each is labelled in
settings.json and docs/INJECTION_TEST.md):
  - limb darkening (how the star's edge is dimmer than its centre): u = (0.4, 0.25)
  - physical planet size range: radius ratio 0.02 to 0.15
  - "deep" unphysical planets: radius ratio 0.35 to 0.60
  - "long" unphysical planets: dip 2.5x longer than physics allows
  - shortest period considered: 0.5 days (and never closer than 1.5 stellar
    radii from the star's centre)
  - 50 + 50 planets per star
Constants: GM_sun and R_sun are the IAU 2015 nominal values.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments"
DEFAULT_LOG_CSV = ROOT / "data" / "runs_log.csv"
DEFAULT_OUT_ROOT = ROOT / "data" / "injections"
DEFAULT_PY_PCE = ROOT / ".venv" / "bin" / "python"

# IAU 2015 nominal solar values (Resolution B3).
GM_SUN = 1.3271244e20   # m^3 / s^2
R_SUN = 6.957e8         # m
SECONDS_PER_DAY = 86400.0

# --- Assumptions (not from a published source; see the module docstring) ---
LD_U = (0.4, 0.25)            # quadratic limb darkening
K_PHYSICAL = (0.02, 0.15)     # planet/star radius ratio, physical group
K_DEEP = (0.35, 0.60)         # radius ratio, "deep" unphysical group
LONG_FACTOR = 2.5             # "long" planets: duration this many times too long
LONG_B_MAX = 0.2              # impact parameter cap for "long" planets
MIN_A_OVER_RS = 1.5           # orbit never closer than this many stellar radii
DEFAULT_P_MIN = 0.5           # days
DEFAULT_N_PHYSICAL = 50
DEFAULT_N_UNPHYSICAL = 50

MIN_TRANSITS = 2              # a fake planet must dip at least this often in the data
MIN_COVERAGE = 0.5            # share of a transit's points that must exist to count it

MANIFEST_COLUMNS = [
    "star_id", "sector", "planet_id", "group", "kind", "period_days", "t0_btjd",
    "radius_ratio", "depth_injected", "duration_hours", "max_physical_duration_hours",
    "duration_ratio", "a_over_rs", "impact_parameter", "inclination_deg",
    "n_transits_in_data", "file",
]


# ---------------------------------------------------------------------------
# Pure helpers (numpy only; no lightkurve or batman)
# ---------------------------------------------------------------------------

def parse_lightcurve_name(path) -> tuple[str, int]:
    """'TIC_4328_sector38_spoc120s_flat.fits' -> ('TIC_4328', 38)."""
    name = Path(path).name
    m = re.fullmatch(r"TIC_(\d+)_sector(\d+)_spoc120s_flat\.fits", name)
    if not m:
        raise ValueError(
            f"Cannot read the star and sector from the file name {name!r}. Expected "
            "the name fetch_lightcurve.py writes, e.g. TIC_4328_sector38_spoc120s_flat.fits"
        )
    return f"TIC_{int(m.group(1))}", int(m.group(2))


def check_quiet(log_csv: Path, star: str, sector: int) -> None:
    """Hard error unless the latest complete run of this star+sector was 'inconclusive'."""
    log_csv = Path(log_csv)
    if not log_csv.exists():
        raise ValueError(
            f"{log_csv} not found. Run run_star.py on {star} first, so we know it is quiet."
        )
    last = None
    with open(log_csv, newline="") as f:
        for row in csv.DictReader(f):
            if (row.get("star_id") == star and str(row.get("sector")) == str(sector)
                    and row.get("status") == "complete"):
                last = row
    if last is None:
        raise ValueError(
            f"No completed run of {star} sector {sector} in {log_csv}. "
            f"Run run_star.py on {star} first."
        )
    if last.get("verdict") != "inconclusive":
        raise ValueError(
            f"{star} sector {sector} is not a quiet star: its latest run gave verdict "
            f"{last.get('verdict')!r}, not 'inconclusive'. TLS found a signal, so real "
            "dips would mix with the fake ones. Pick another star."
        )


def a_over_rs(period_days: float, mass_msun: float, radius_rsun: float) -> float:
    """Orbit size in stellar radii, from Kepler's third law (circular orbit)."""
    a_m = (GM_SUN * mass_msun * (period_days * SECONDS_PER_DAY) ** 2
           / (4 * np.pi ** 2)) ** (1 / 3)
    return float(a_m / (radius_rsun * R_SUN))


def period_for_a_over_rs(a_rs: float, mass_msun: float, radius_rsun: float) -> float:
    """Period (days) at which the orbit is `a_rs` stellar radii across."""
    a_m = a_rs * radius_rsun * R_SUN
    return float(2 * np.pi * np.sqrt(a_m ** 3 / (GM_SUN * mass_msun)) / SECONDS_PER_DAY)


def duration_hours(period_days: float, a_rs: float, k: float, b: float) -> float:
    """First-to-last-contact transit length (hours), circular orbit.

    k is the planet/star radius ratio and b the impact parameter (how far from
    the star's centre the planet crosses, in stellar radii).
    """
    sin_i = np.sqrt(1.0 - (b / a_rs) ** 2)
    arg = np.sqrt((1.0 + k) ** 2 - b ** 2) / (a_rs * sin_i)
    if not (0.0 < arg < 1.0):
        raise ValueError(f"No transit for a/Rs={a_rs:.3f}, k={k:.3f}, b={b:.3f}")
    return float(period_days / np.pi * np.arcsin(arg) * 24.0)


def count_observed_transits(time, t0: float, period: float, duration_days: float,
                            cadence_days: float, min_coverage: float = MIN_COVERAGE) -> int:
    """How many transits have enough real data points to be seen."""
    time = np.asarray(time, dtype=float)
    expected = duration_days / cadence_days
    n_lo = int(np.floor((time[0] - t0) / period)) - 1
    n_hi = int(np.ceil((time[-1] - t0) / period)) + 1
    seen = 0
    for n in range(n_lo, n_hi + 1):
        mid = t0 + n * period
        lo = np.searchsorted(time, mid - duration_days / 2, side="left")
        hi = np.searchsorted(time, mid + duration_days / 2, side="right")
        if hi - lo >= min_coverage * expected:
            seen += 1
    return seen


def _log_uniform_stratified(rng, lo: float, hi: float, n: int) -> np.ndarray:
    """n values spread evenly over log(lo)..log(hi), one random draw per slice."""
    edges = np.linspace(np.log(lo), np.log(hi), n + 1)
    return np.exp(rng.uniform(edges[:-1], edges[1:]))


def draw_planets(time, mass_msun: float, radius_rsun: float, n_physical: int,
                 n_unphysical: int, seed: int, p_min: float = DEFAULT_P_MIN,
                 max_tries: int = 500) -> list[dict]:
    """Draw the fake planets. Pure numpy; the same seed gives the same planets."""
    time = np.sort(np.asarray(time, dtype=float))
    if len(time) < 10:
        raise ValueError("Light curve has too few points.")
    if n_physical < 0 or n_unphysical < 0 or n_physical + n_unphysical == 0:
        raise ValueError("Need at least one fake planet.")
    rng = np.random.default_rng(seed)
    cadence = float(np.median(np.diff(time)))
    baseline = float(time[-1] - time[0])
    p_max = baseline / 2.0                      # two transits must fit in the data
    p_lo = max(p_min, period_for_a_over_rs(MIN_A_OVER_RS, mass_msun, radius_rsun))
    p_lo_long = max(p_lo, period_for_a_over_rs(MIN_A_OVER_RS * LONG_FACTOR,
                                               mass_msun, radius_rsun))
    if p_lo >= p_max:
        raise ValueError(f"Period range is empty: {p_lo:.3f} to {p_max:.3f} days.")
    n_long = n_unphysical // 2
    n_deep = n_unphysical - n_long
    if n_long and p_lo_long >= p_max:
        raise ValueError("No period is long enough for the 'long' unphysical planets.")

    specs = ([("physical", "physical", p_lo)] * n_physical
             + [("unphysical", "deep", p_lo)] * n_deep
             + [("unphysical", "long", p_lo_long)] * n_long)
    planets: list[dict] = []
    for kind_key in ("physical", "deep", "long"):
        group_specs = [s for s in specs if s[1] == kind_key]
        n = len(group_specs)
        if n == 0:
            continue
        lo = group_specs[0][2]
        periods = _log_uniform_stratified(rng, lo, p_max, n)
        for period in periods:
            period = float(period)
            if kind_key == "deep":
                k = float(rng.uniform(*K_DEEP))
            else:
                k = float(np.exp(rng.uniform(np.log(K_PHYSICAL[0]), np.log(K_PHYSICAL[1]))))
            a_phys = a_over_rs(period, mass_msun, radius_rsun)
            if kind_key == "long":
                a_rs = a_phys / LONG_FACTOR
                b = float(rng.uniform(0.0, LONG_B_MAX))
            else:
                a_rs = a_phys
                b = float(rng.uniform(0.0, 1.0 - k))
            dur = duration_hours(period, a_rs, k, b)
            dur_max = duration_hours(period, a_phys, k, 0.0)
            for _ in range(max_tries):
                t0 = float(time[0] + rng.uniform(0.0, period))
                n_seen = count_observed_transits(time, t0, period, dur / 24.0, cadence)
                if n_seen >= MIN_TRANSITS:
                    break
            else:
                raise ValueError(
                    f"Could not place a {period:.3f}-day planet with {MIN_TRANSITS} "
                    "transits in the data.")
            planets.append({
                "group": "physical" if kind_key == "physical" else "unphysical",
                "kind": kind_key, "period_days": period, "t0_btjd": t0,
                "radius_ratio": k, "a_over_rs": float(a_rs), "impact_parameter": b,
                "inclination_deg": float(np.degrees(np.arccos(b / a_rs))),
                "duration_hours": dur, "max_physical_duration_hours": dur_max,
                "duration_ratio": dur / dur_max, "n_transits_in_data": n_seen,
            })
    for i, p in enumerate(planets, start=1):
        p["planet_id"] = i
    return planets


def write_manifest(path: Path, rows: list[dict]) -> None:
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=MANIFEST_COLUMNS)
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{r[k]:.8g}" if isinstance(r.get(k), float) else r.get(k, ""))
                        for k in MANIFEST_COLUMNS})


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# Needs batman (TLS venv)
# ---------------------------------------------------------------------------

def _batman_params(planet: dict, u=LD_U):
    import batman

    p = batman.TransitParams()
    p.t0 = planet["t0_btjd"]
    p.per = planet["period_days"]
    p.rp = planet["radius_ratio"]
    p.a = planet["a_over_rs"]
    p.inc = planet["inclination_deg"]
    p.ecc = 0.0
    p.w = 90.0
    p.u = list(u)
    p.limb_dark = "quadratic"
    return p


def transit_model(time, planet: dict, u=LD_U) -> np.ndarray:
    """Relative flux of the star with this planet transiting (1.0 = no dip)."""
    import batman

    params = _batman_params(planet, u)
    t = np.ascontiguousarray(time, dtype=float)
    return np.asarray(batman.TransitModel(params, t).light_curve(params), dtype=float)


def measured_depth(planet: dict, u=LD_U) -> float:
    """Depth of the dip at its deepest point, from the model itself."""
    half = planet["duration_hours"] / 24.0
    t = planet["t0_btjd"] + np.linspace(-half, half, 4001)
    return float(1.0 - transit_model(t, planet, u).min())


def inject(flux, model) -> np.ndarray:
    """Multiply the fake transit into the real flux, so the real noise stays."""
    flux = np.asarray(flux, dtype=float)
    model = np.asarray(model, dtype=float)
    if flux.shape != model.shape:
        raise ValueError("flux and model must have the same length")
    return flux * model


# ---------------------------------------------------------------------------
# Needs lightkurve (TLS venv) and the PCE venv (called as a subprocess)
# ---------------------------------------------------------------------------

def default_runner(cmd: list[str]) -> int:
    return subprocess.run(cmd).returncode


def run_pce(star: str, baseline_days: float, out_dir: Path, py_pce: Path,
            runner=default_runner) -> dict:
    """Run PCE in its own venv; keep its JSON as out_dir/pce_zones.json."""
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [str(c) for c in (py_pce, EXP / "run_pce_standalone.py", star,
                            "--baseline", baseline_days, "--output-dir", out_dir)]
    if runner(cmd) != 0:
        raise RuntimeError("PCE step failed.")
    produced = out_dir / f"{star}.json"
    pce = json.loads(produced.read_text())
    if pce.get("star_id") != star:
        raise ValueError(f"PCE result is for {pce.get('star_id')!r}, expected {star!r}.")
    produced.replace(out_dir / "pce_zones.json")
    return pce


def read_lightcurve(path: Path):
    import lightkurve as lk

    lc = lk.read(str(path))
    time = np.asarray(lc.time.value, dtype=float)
    flux = np.asarray(lc.flux.value, dtype=float)
    err = np.asarray(lc.flux_err.value, dtype=float)
    ok = np.isfinite(time) & np.isfinite(flux) & np.isfinite(err)
    if not ok.all():
        raise ValueError(f"{path.name} has {int((~ok).sum())} non-finite points.")
    order = np.argsort(time)
    return time[order], flux[order], err[order]


def run(lightcurve: Path, n_physical: int = DEFAULT_N_PHYSICAL,
        n_unphysical: int = DEFAULT_N_UNPHYSICAL, seed: int = 42,
        p_min: float = DEFAULT_P_MIN, out_root: Path = DEFAULT_OUT_ROOT,
        log_csv: Path = DEFAULT_LOG_CSV, py_pce: Path = DEFAULT_PY_PCE,
        overwrite: bool = False, runner=default_runner) -> dict:
    import batman

    from fetch_lightcurve import build_flat_lightcurve

    lightcurve = Path(lightcurve)
    if not lightcurve.exists():
        raise ValueError(f"Light curve not found: {lightcurve}")
    star, sector = parse_lightcurve_name(lightcurve)
    check_quiet(log_csv, star, sector)

    out_dir = Path(out_root) / f"{star}_sector{sector:02d}"
    if (out_dir / "manifest.csv").exists():
        if not overwrite:
            raise ValueError(f"{out_dir} already has injections. Use --overwrite to replace them.")
        shutil.rmtree(out_dir)

    time, flux, err = read_lightcurve(lightcurve)
    baseline = float(time[-1] - time[0])
    pce = run_pce(star, baseline, out_dir, py_pce, runner)
    stellar = pce["zone_map"]["stellar"]
    mass, radius = float(stellar["mass_msun"]), float(stellar["radius_rsun"])

    planets = draw_planets(time, mass, radius, n_physical, n_unphysical, seed, p_min)
    tic = star.split("_")[1]
    for p in planets:
        model = transit_model(time, p)
        p["depth_injected"] = measured_depth(p)
        p["star_id"], p["sector"] = star, sector
        p["file"] = f"inj_{p['planet_id']:04d}.fits"
        injected = inject(flux, model)
        build_flat_lightcurve(time, injected, err, tic, sector).to_fits(
            str(out_dir / p["file"]), overwrite=True)

    write_manifest(out_dir / "manifest.csv", planets)
    settings = {
        "star_id": star, "sector": sector, "source_lightcurve": str(lightcurve),
        "source_sha256": sha256_of(lightcurve), "n_points": int(len(time)),
        "baseline_days": baseline, "seed": seed, "n_physical": n_physical,
        "n_unphysical": n_unphysical, "p_min_days": p_min,
        "p_max_days": baseline / 2.0, "stellar_mass_msun": mass,
        "stellar_radius_rsun": radius, "batman_version": batman.__version__,
        "assumptions": {
            "limb_darkening_u": list(LD_U), "radius_ratio_physical": list(K_PHYSICAL),
            "radius_ratio_deep": list(K_DEEP), "long_duration_factor": LONG_FACTOR,
            "long_impact_parameter_max": LONG_B_MAX, "min_a_over_rs": MIN_A_OVER_RS,
            "min_transits": MIN_TRANSITS, "min_coverage": MIN_COVERAGE,
            "note": "None of these has a published source checked yet.",
        },
    }
    (out_dir / "settings.json").write_text(json.dumps(settings, indent=2))
    return {"out_dir": out_dir, "n_planets": len(planets), "settings": settings}


def parse_args(argv=None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Inject fake planets into a quiet star's light curve.")
    p.add_argument("lightcurve", type=Path,
                   help="Flattened light curve, e.g. data/real_lightcurves/TIC_4328_sector38_spoc120s_flat.fits")
    p.add_argument("--n-physical", type=int, default=DEFAULT_N_PHYSICAL)
    p.add_argument("--n-unphysical", type=int, default=DEFAULT_N_UNPHYSICAL)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--p-min", type=float, default=DEFAULT_P_MIN, help="Shortest period, days")
    p.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    p.add_argument("--log-csv", type=Path, default=DEFAULT_LOG_CSV)
    p.add_argument("--python-pce", type=Path, default=DEFAULT_PY_PCE)
    p.add_argument("--overwrite", action="store_true")
    return p.parse_args(argv)


def main(argv=None) -> int:
    a = parse_args(argv)
    try:
        res = run(a.lightcurve, a.n_physical, a.n_unphysical, a.seed, a.p_min,
                  a.out_root, a.log_csv, a.python_pce, a.overwrite)
    except (ValueError, RuntimeError) as exc:
        print(f"\nERROR: {exc}", file=sys.stderr)
        return 1
    print(f"\nInjected {res['n_planets']} fake planets.\nFolder: {res['out_dir']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
