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
  4. Works out what the TLS search can actually reach on this star (see
     "TLS reach" below), so that no fake planet is one TLS cannot measure.
  5. Draws fake planets from the star's own mass and radius, in two groups:
       physical    a planet that real physics allows around this star
       unphysical  a planet that real physics does not allow:
                     deep  - a dip far deeper than any planet can make
                     long  - a dip at least 10% longer than PCE's widest
                             allowed dip at that period, but still inside the
                             longest dip TLS will try (only where such a dip
                             exists; on some stars there is no such period
                             and the group is left out)
  6. Multiplies each fake transit into the real light curve (so the real
     noise stays) and saves one FITS file per fake planet.
  7. Writes manifest.csv (one row per fake planet, with every number used),
     settings.json (everything needed to repeat the run) and pce_zones.json.

TLS reach (why the "long" planets are built this way):
  run_tls_standalone.py gives TLS the star's catalog mass and radius with their
  uncertainties. TLS 1.32 then (a) only searches periods from an orbit 3 stellar
  radii across up to half the data length, and (b) for each period only tries
  dip lengths between a floor (a small planet crossing the star's centre, with
  the star's lowest mass and radius) and a ceiling (a planet 2 Jupiter radii
  across, with the star's highest mass and radius; never more than 12% of the
  period). A dip longer than the ceiling cannot be measured by TLS, so a fake
  made 2.5 times too long (the old design) only tested TLS's ceiling, not PCE.
  This script mirrors those rules (see the TLS_* constants) and records, for
  every fake planet, the floor, the ceiling and PCE's widest allowed length.

The "physical" planets are built from physics alone (Kepler's third law with
the star's mass and radius). They are NOT chosen to fit PCE's zones. Whether
PCE's zones contain them is what the later scoring step tests.

Output folder: data/injections/<star_id>_sector<NN>/

Assumptions (no published source checked yet; each is labelled in
settings.json and docs/INJECTION_TEST.md):
  - limb darkening (how the star's edge is dimmer than its centre): u = (0.4, 0.25)
  - physical planet size range: radius ratio 0.02 to 0.15
  - "deep" unphysical planets: radius ratio 0.35 to 0.60
  - "long" unphysical planets: dip 1.10x PCE's widest allowed length at the
    most, up to 0.95x TLS's ceiling; radius ratio 0.05 to 0.15; impact parameter
    up to 0.2
  - shortest period considered: 0.5 days, never closer than 1.5 stellar radii
    from the star's centre, and never below TLS's own shortest period (x1.02)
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
from typing import Callable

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
LONG_OVER_PCE = 1.10          # "long" dips are at least this many times PCE's widest allowed length
LONG_TLS_SHARE = 0.95         # ... and at most this share of TLS's longest dip
LONG_K = (0.05, 0.15)         # radius ratio, "long" group (deep enough for TLS to see)
LONG_B_MAX = 0.2              # impact parameter cap for "long" planets
MIN_A_OVER_RS = 1.5           # orbit never closer than this many stellar radii
DEFAULT_P_MIN = 0.5           # days
DEFAULT_N_PHYSICAL = 50
DEFAULT_N_UNPHYSICAL = 50

# --- What TLS 1.32 can reach (copied from transitleastsquares: tls_constants.py, grid.py) ---
TLS_G = 6.673e-11             # m^3 / kg / s^2
TLS_R_SUN = 695508000.0       # m
TLS_R_JUP = 69911000.0        # m
TLS_M_SUN = 1.989e30          # kg
TLS_MAX_PERIOD_SHARE = 0.12   # TLS never tries a dip longer than this share of the period
TLS_MIN_A_OVER_RS = 3.0       # TLS's shortest period: orbit this many stellar radii across
TLS_PERIOD_MARGIN = 1.02      # stay this far above TLS's shortest period

MIN_TRANSITS = 2              # a fake planet must dip at least this often in the data
MIN_COVERAGE = 0.5            # share of a transit's points that must exist to count it

MANIFEST_COLUMNS = [
    "star_id", "sector", "planet_id", "group", "kind", "period_days", "t0_btjd",
    "radius_ratio", "depth_injected", "duration_hours", "max_physical_duration_hours",
    "duration_ratio", "pce_duration_max_hours", "tls_duration_floor_hours",
    "tls_duration_ceiling_hours", "duration_inside_tls_range", "a_over_rs",
    "impact_parameter", "inclination_deg", "n_transits_in_data", "file",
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


def a_over_rs_for_duration(period_days: float, duration_hours_: float, k: float, b: float) -> float:
    """Orbit size (stellar radii) that gives exactly this dip length. Inverse of duration_hours."""
    arg = np.sin(np.pi * duration_hours_ / (24.0 * period_days))
    if not 0.0 < arg < 1.0:
        raise ValueError(f"No orbit gives a {duration_hours_:.3g} h dip at {period_days:.3g} d")
    return float(np.sqrt(b ** 2 + ((1.0 + k) ** 2 - b ** 2) / arg ** 2))


def _tls_t14_hours(period_days: float, mass: float, radius: float, small: bool) -> float:
    """TLS's T14 rule (grid.py), in hours: longest dip for this star and period."""
    p = period_days * SECONDS_PER_DAY
    r_s, m_s = TLS_R_SUN * radius, TLS_M_SUN * mass
    size = r_s if small else r_s + 2.0 * TLS_R_JUP       # small planet, or 2 Jupiter radii
    share = size * (4.0 * p / (np.pi * TLS_G * m_s)) ** (1.0 / 3.0) / p
    return float(min(share, TLS_MAX_PERIOD_SHARE) * period_days * 24.0)


class Reach:
    """What TLS can reach on one star, plus PCE's widest allowed dip length.

    mass_lo/hi and radius_lo/hi are the catalog bounds (value -/+ uncertainty) that
    run_tls_standalone.py hands to TLS. pce_duration_max(period) gives PCE's widest
    allowed dip length in hours at that period.
    """

    def __init__(self, mass: float, mass_lo: float, mass_hi: float, radius: float,
                 radius_lo: float, radius_hi: float, baseline_days: float,
                 pce_duration_max: Callable[[float], float]):
        self.mass, self.mass_lo, self.mass_hi = mass, mass_lo, mass_hi
        self.radius, self.radius_lo, self.radius_hi = radius, radius_lo, radius_hi
        self.baseline_days = baseline_days
        self.pce_duration_max = pce_duration_max

    def tls_period_min(self) -> float:
        """Shortest period TLS searches: an orbit TLS_MIN_A_OVER_RS stellar radii across."""
        return period_for_a_over_rs(TLS_MIN_A_OVER_RS, self.mass, self.radius)  # IAU vs TLS constants differ by <0.1%

    def tls_duration_ceiling(self, period_days: float) -> float:
        """Longest dip (hours) TLS tries at this period."""
        base = _tls_t14_hours(period_days, self.mass_hi, self.radius_hi, small=False)
        return base * (1.0 + period_days / self.baseline_days)      # TLS's partial-transit allowance

    def tls_duration_floor(self, period_days: float) -> float:
        """Shortest dip (hours) TLS tries at this period."""
        return _tls_t14_hours(period_days, self.mass_lo, self.radius_lo, small=True)


def reach_from_pce(pce: dict, baseline_days: float) -> Reach:
    """Build the Reach from PCE's own output (the star values and the zones it used)."""
    from compare_pce_tls import _duration_range

    try:
        zm = pce["zone_map"]
        st = zm["stellar"]
        m, r = float(st["mass_msun"]), float(st["radius_rsun"])
        mass_lo, mass_hi = m - float(st["mass_err_lo_msun"]), m + float(st["mass_err_hi_msun"])
        r_lo, r_hi = r - float(st["radius_err_lo_rsun"]), r + float(st["radius_err_hi_rsun"])
        z1, z2 = zm["zone1"], zm["zone2"]
    except (KeyError, TypeError) as exc:
        raise ValueError(f"PCE result is missing {exc}: cannot work out what TLS can reach.") from exc
    if min(mass_lo, r_lo) <= 0:
        raise ValueError("Star mass or radius minus its uncertainty is not positive.")

    def pce_max(period: float) -> float:
        return max(_duration_range(z1, period)[1], _duration_range(z2, period)[1])

    return Reach(m, mass_lo, mass_hi, r, r_lo, r_hi, float(baseline_days), pce_max)


def search_period_floor(p_min: float, mass: float, radius: float, reach: Reach | None) -> float:
    """Shortest period a fake planet may have."""
    lo = max(p_min, period_for_a_over_rs(MIN_A_OVER_RS, mass, radius))
    if reach is not None:
        lo = max(lo, reach.tls_period_min() * TLS_PERIOD_MARGIN)
    return lo


def long_period_range(reach: Reach, p_lo: float, p_max: float, n: int = 1000):
    """Periods where a dip can be both >= LONG_OVER_PCE x PCE's widest allowed length
    and <= LONG_TLS_SHARE x TLS's longest dip. Returns (lo, hi), or None if there are none."""
    grid = np.exp(np.linspace(np.log(p_lo), np.log(p_max), n))
    ok = [LONG_TLS_SHARE * reach.tls_duration_ceiling(p) >= LONG_OVER_PCE * reach.pce_duration_max(p)
          for p in grid]
    if not ok[-1]:
        return None
    i = n - 1
    while i > 0 and ok[i - 1]:
        i -= 1
    lo = float(grid[i])
    return (lo, float(p_max)) if lo < 0.98 * p_max else None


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


def _draw_long(rng, period: float, reach: Reach, max_tries: int):
    """One 'long' planet: a dip longer than PCE allows, but inside what TLS can measure."""
    d_lo = LONG_OVER_PCE * reach.pce_duration_max(period)
    d_hi = LONG_TLS_SHARE * reach.tls_duration_ceiling(period)
    for _ in range(max_tries):
        k = float(np.exp(rng.uniform(np.log(LONG_K[0]), np.log(LONG_K[1]))))
        b = float(rng.uniform(0.0, LONG_B_MAX))
        dur = float(rng.uniform(d_lo, d_hi)) if d_hi > d_lo else float(d_lo)
        try:
            a_rs = a_over_rs_for_duration(period, dur, k, b)
        except ValueError:
            continue
        if a_rs >= MIN_A_OVER_RS:
            return k, b, a_rs, duration_hours(period, a_rs, k, b)
    raise ValueError(f"Could not build a 'long' planet at {period:.3f} days.")


def draw_planets(time, mass_msun: float, radius_rsun: float, n_physical: int,
                 n_unphysical: int, seed: int, p_min: float = DEFAULT_P_MIN,
                 max_tries: int = 500, reach: Reach | None = None) -> list[dict]:
    """Draw the fake planets. Pure numpy; the same seed gives the same planets.

    With `reach` (what TLS can reach, and PCE's widest allowed dip), every period is
    at least TLS's shortest period, the 'long' group is built to be measurable by TLS,
    and each planet records its TLS floor and ceiling. Without it there is no way to
    know what TLS can measure, so the unphysical group is all 'deep'.
    """
    time = np.sort(np.asarray(time, dtype=float))
    if len(time) < 10:
        raise ValueError("Light curve has too few points.")
    if n_physical < 0 or n_unphysical < 0 or n_physical + n_unphysical == 0:
        raise ValueError("Need at least one fake planet.")
    rng = np.random.default_rng(seed)
    cadence = float(np.median(np.diff(time)))
    baseline = float(time[-1] - time[0])
    p_max = baseline / 2.0                      # two transits must fit in the data
    p_lo = search_period_floor(p_min, mass_msun, radius_rsun, reach)
    if p_lo >= p_max:
        raise ValueError(f"Period range is empty: {p_lo:.3f} to {p_max:.3f} days.")
    long_range = long_period_range(reach, p_lo, p_max) if reach is not None else None
    n_long = n_unphysical // 2 if long_range else 0
    n_deep = n_unphysical - n_long

    groups = (("physical", n_physical, p_lo), ("deep", n_deep, p_lo),
              ("long", n_long, long_range[0] if long_range else p_lo))
    planets: list[dict] = []
    for kind_key, n, lo in groups:
        if n == 0:
            continue
        periods = _log_uniform_stratified(rng, lo, p_max, n)
        for period in periods:
            period = float(period)
            a_phys = a_over_rs(period, mass_msun, radius_rsun)
            if kind_key == "long":
                k, b, a_rs, dur = _draw_long(rng, period, reach, max_tries)
            else:
                if kind_key == "deep":
                    k = float(rng.uniform(*K_DEEP))
                else:
                    k = float(np.exp(rng.uniform(np.log(K_PHYSICAL[0]), np.log(K_PHYSICAL[1]))))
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
            planet = {
                "group": "physical" if kind_key == "physical" else "unphysical",
                "kind": kind_key, "period_days": period, "t0_btjd": t0,
                "radius_ratio": k, "a_over_rs": float(a_rs), "impact_parameter": b,
                "inclination_deg": float(np.degrees(np.arccos(b / a_rs))),
                "duration_hours": dur, "max_physical_duration_hours": dur_max,
                "duration_ratio": dur / dur_max, "n_transits_in_data": n_seen,
            }
            if reach is not None:
                floor, ceiling = reach.tls_duration_floor(period), reach.tls_duration_ceiling(period)
                planet.update(
                    pce_duration_max_hours=reach.pce_duration_max(period),
                    tls_duration_floor_hours=floor, tls_duration_ceiling_hours=ceiling,
                    duration_inside_tls_range="yes" if floor <= dur <= ceiling else "no")
            planets.append(planet)
    for i, p in enumerate(planets, start=1):
        p["planet_id"] = i
    return planets


def reach_summary(reach: Reach, p_lo: float, p_max: float, long_range) -> dict:
    """What goes into settings.json (and so into the report) about TLS's limits."""
    grid = np.exp(np.linspace(np.log(p_lo), np.log(p_max), 8))
    return {
        "tls_period_min_days": reach.tls_period_min(), "tls_period_max_days": p_max,
        "star_values_given_to_tls": {
            "mass_msun": [reach.mass_lo, reach.mass, reach.mass_hi],
            "radius_rsun": [reach.radius_lo, reach.radius, reach.radius_hi],
            "note": "low, middle, high; the floor uses the low values, the ceiling the high ones"},
        "long_planet_period_range_days": list(long_range) if long_range else None,
        "duration_limits": [
            {"period_days": float(p), "tls_floor_hours": reach.tls_duration_floor(p),
             "tls_ceiling_hours": reach.tls_duration_ceiling(p),
             "pce_widest_hours": reach.pce_duration_max(p)} for p in grid],
    }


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
    reach = reach_from_pce(pce, baseline)

    planets = draw_planets(time, mass, radius, n_physical, n_unphysical, seed, p_min, reach=reach)
    p_lo = search_period_floor(p_min, mass, radius, reach)
    long_range = long_period_range(reach, p_lo, baseline / 2.0)
    n_long = sum(p["kind"] == "long" for p in planets)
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
        "n_long_planets": n_long,
        "tls_reach": reach_summary(reach, p_lo, baseline / 2.0, long_range),
        "assumptions": {
            "limb_darkening_u": list(LD_U), "radius_ratio_physical": list(K_PHYSICAL),
            "radius_ratio_deep": list(K_DEEP), "radius_ratio_long": list(LONG_K),
            "long_at_least_times_pce_widest": LONG_OVER_PCE,
            "long_at_most_share_of_tls_ceiling": LONG_TLS_SHARE,
            "long_impact_parameter_max": LONG_B_MAX, "min_a_over_rs": MIN_A_OVER_RS,
            "tls_shortest_period_margin": TLS_PERIOD_MARGIN,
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
    if res["settings"]["n_unphysical"] and not res["settings"]["n_long_planets"]:
        print("NOTE: no 'long' fake planets were made for this star: on no period can a dip be "
              "both longer than PCE allows and inside what TLS can measure. All unphysical "
              "planets are 'deep'. The report says the same.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
