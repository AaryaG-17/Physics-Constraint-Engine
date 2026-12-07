"""
compare_pce_tls.py — Compare one PCE run against one TLS run on the same star.

PCE and TLS are run independently (TLS given the star's mass and radius).
This script asks two questions:

  1. Containment (is PCE valid?): does the signal TLS found lie inside PCE's
     zones?  Period, duration (checked against the period-dependent envelope
     at the detected period) and depth each get Zone 1, Zone 2 or miss.
  2. Tightness (is PCE useful?): are PCE's zones narrower than the region TLS
     searched anyway?

Usage:
    python experiments/compare_pce_tls.py data/pce_runs/TIC_25155310.json \\
        data/tls_runs/TIC_25155310.json

Writes data/compare_runs/<star>.json and <star>.md, prints one console line.

Only json and numpy are used, so it runs in either venv.

Input policy: wrong star, mismatched stellar values, or a run file missing a
required field is a hard error (ValueError). A baseline or min-transit
mismatch is recorded in the result and report as a warning, because the two
runners derive their baselines differently (see the handover note).

Verdicts:
    core          period, duration and depth all in Zone 1
    pass          nothing missed, at least one only in Zone 2
    fail          at least one of the three outside Zone 2
    inconclusive  TLS did not find a significant signal (containment is still
                  reported, but it says nothing about PCE)
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT_DIR = ROOT / "data" / "compare_runs"

# --- Assumptions (each needs a primary-source citation before publication) ---
# TLS detection significance. Hippke & Heller 2019, A&A 623, A39 (the TLS
# paper) is the source to check for the SDE and FAP convention. These are
# defaults, not verified values; override on the command line.
DEFAULT_SDE_MIN = 9.0
DEFAULT_FAP_MAX = 0.01
# Odd/even depth mismatch, in sigma, as reported by TLS. Same source to check.
DEFAULT_ODD_EVEN_MAX_SIGMA = 3.0
# TLS's own depth floor (transit_depth_min default, 10 ppm), from reading
# the TLS 1.32 source as recorded in the handover note.
TLS_DEFAULT_DEPTH_FLOOR = 10e-6
# Stellar values the old tests once wrote into the real cache (handover note).
KNOWN_MOCK_STELLAR = (1.03, 1.13)  # (M_sun, R_sun)

BASELINE_REL_TOL = 0.01
STELLAR_REL_TOL = 1e-6
BORDERLINE_DECADES = 0.05
ALIAS_RATIOS = (0.5, 2.0, 1.0 / 3.0, 3.0)
ALIAS_LABELS = ("half", "double", "third", "triple")


# ---------------------------------------------------------------------------
# Loading and input checks
# ---------------------------------------------------------------------------

def _get(d: dict, path: str):
    cur = d
    for key in path.split("."):
        if not isinstance(cur, dict) or key not in cur:
            raise KeyError(path)
        cur = cur[key]
    return cur


def _require(d: dict, paths: list[str], label: str) -> None:
    missing = []
    for p in paths:
        try:
            if _get(d, p) is None:
                missing.append(p)
        except KeyError:
            missing.append(p)
    if missing:
        raise ValueError(
            f"{label} file is missing required fields: {', '.join(missing)}. "
            "Re-run the runner so it writes them."
        )


_ZONE_FIELDS = ["period_min", "period_max", "duration_min", "duration_max",
                "depth_min", "depth_max"]
_PCE_REQUIRED = (
    ["star_id", "run_params.observation_baseline_days", "run_params.min_transits",
     "zone_map.stellar.mass_msun", "zone_map.stellar.mass_err_lo_msun",
     "zone_map.stellar.mass_err_hi_msun", "zone_map.stellar.radius_rsun",
     "zone_map.stellar.radius_err_lo_rsun", "zone_map.stellar.radius_err_hi_rsun",
     "zone_map.stellar.fetch_timestamp"]
    + [f"zone_map.{z}.{f}" for z in ("zone1", "zone2") for f in _ZONE_FIELDS]
)
_TLS_REQUIRED = (
    ["star_id", "periods", "run_params.observation_baseline_days",
     "run_params.n_transits_min"]
    + [f"run_params.{k}" for k in ("R_star", "R_star_min", "R_star_max",
                                   "M_star", "M_star_min", "M_star_max")]
    + [f"best_fit.{k}" for k in ("period", "duration_days", "depth", "SDE",
                                 "FAP", "odd_even_mismatch")]
)


def load_run(path: Path) -> dict:
    return json.loads(Path(path).read_text())


def _tic_digits(star_id: str) -> str:
    return "".join(ch for ch in str(star_id) if ch.isdigit())


def _close(a: float, b: float, rel: float) -> bool:
    return abs(a - b) <= rel * max(abs(a), abs(b), 1e-300)


def check_inputs(pce: dict, tls: dict) -> list[dict]:
    """Validate the pair. Raises ValueError on a hard failure; returns the
    list of checks (each with ok / severity) otherwise."""
    _require(pce, _PCE_REQUIRED, "PCE")
    _require(tls, _TLS_REQUIRED, "TLS")

    if _tic_digits(pce["star_id"]) != _tic_digits(tls["star_id"]):
        raise ValueError(
            f"Different stars: PCE is {pce['star_id']}, TLS is {tls['star_id']}"
        )

    s = pce["zone_map"]["stellar"]
    r = tls["run_params"]
    expected = {
        "M_star": s["mass_msun"],
        "M_star_min": s["mass_msun"] - s["mass_err_lo_msun"],
        "M_star_max": s["mass_msun"] + s["mass_err_hi_msun"],
        "R_star": s["radius_rsun"],
        "R_star_min": s["radius_rsun"] - s["radius_err_lo_rsun"],
        "R_star_max": s["radius_rsun"] + s["radius_err_hi_rsun"],
    }
    bad = [k for k, v in expected.items() if not _close(float(r[k]), float(v), STELLAR_REL_TOL)]
    if bad:
        raise ValueError(
            "PCE and TLS used different stellar values for: "
            + ", ".join(f"{k} (PCE {expected[k]:.6g} vs TLS {r[k]:.6g})" for k in bad)
        )

    checks = [{"name": "same_star", "ok": True, "severity": "error"},
              {"name": "same_stellar_values", "ok": True, "severity": "error"}]

    pb = float(pce["run_params"]["observation_baseline_days"])
    tb = float(r["observation_baseline_days"])
    rel = abs(pb - tb) / max(pb, tb)
    checks.append({"name": "same_baseline", "ok": rel <= BASELINE_REL_TOL,
                   "severity": "warning", "pce_days": pb, "tls_days": tb,
                   "relative_difference": rel})

    pm = int(pce["run_params"]["min_transits"])
    tm = int(r["n_transits_min"])
    checks.append({"name": "same_min_transits", "ok": pm == tm,
                   "severity": "warning", "pce": pm, "tls": tm})
    return checks


# ---------------------------------------------------------------------------
# Containment
# ---------------------------------------------------------------------------

def _margin_decades(value: float, lo: float, hi: float) -> float:
    """Distance to the nearer bound in decades; negative when outside."""
    return float(min(np.log10(value / lo), np.log10(hi / value)))


def _classify(value: float, z1: tuple[float, float], z2: tuple[float, float]) -> dict:
    zone = "zone1" if z1[0] <= value <= z1[1] else (
        "zone2" if z2[0] <= value <= z2[1] else "miss")
    ref = {"zone1": z1, "zone2": z2, "miss": z2}[zone]
    return {"value": float(value), "zone": zone,
            "zone1_range": [float(z1[0]), float(z1[1])],
            "zone2_range": [float(z2[0]), float(z2[1])],
            "margin_decades": _margin_decades(value, *ref)}


def _duration_range(zone: dict, period: float) -> tuple[float, float, str]:
    """Duration range [hr] at `period`: envelope if it covers the period,
    otherwise the zone's scalar bounds."""
    env = zone.get("period_duration_envelope")
    if env:
        p = np.asarray(env["periods"], dtype=float)
        if p.min() <= period <= p.max():
            lo = float(np.interp(period, p, np.asarray(env["duration_min"], dtype=float)))
            hi = float(np.interp(period, p, np.asarray(env["duration_max"], dtype=float)))
            return lo, hi, "envelope"
    return float(zone["duration_min"]), float(zone["duration_max"]), "scalar_fallback"


def containment(pce: dict, tls: dict) -> dict:
    zm = pce["zone_map"]
    z1, z2 = zm["zone1"], zm["zone2"]
    bf = tls["best_fit"]
    period = float(bf["period"])
    duration_hr = float(bf["duration_days"]) * 24.0
    depth = 1.0 - float(bf["depth"])  # TLS reports flux at the transit bottom

    out = {"period": _classify(period, (z1["period_min"], z1["period_max"]),
                               (z2["period_min"], z2["period_max"]))}
    d1 = _duration_range(z1, period)
    d2 = _duration_range(z2, period)
    out["duration"] = _classify(duration_hr, d1[:2], d2[:2])
    out["duration"]["method"] = d1[2] if d1[2] == d2[2] else f"{d1[2]}/{d2[2]}"
    out["depth"] = _classify(depth, (z1["depth_min"], z1["depth_max"]),
                             (z2["depth_min"], z2["depth_max"]))
    return out


def verdict(cont: dict, tls: dict, sde_min: float, fap_max: float) -> tuple[str, str | None]:
    bf = tls["best_fit"]
    sde, fap = float(bf["SDE"]), float(bf["FAP"])
    if not (np.isfinite(sde) and np.isfinite(fap)):
        return "inconclusive", (
            f"TLS gave no usable score (SDE {sde}, FAP {fap}); a non-number is "
            "treated as no significant signal")
    if sde < sde_min or fap > fap_max:
        return "inconclusive", (
            f"TLS signal not significant (SDE {sde:.2f} vs min {sde_min}, "
            f"FAP {fap:.2e} vs max {fap_max})")
    zones = [cont[k]["zone"] for k in ("period", "duration", "depth")]
    if "miss" in zones:
        return "fail", None
    if all(z == "zone1" for z in zones):
        return "core", None
    return "pass", None


# ---------------------------------------------------------------------------
# Tightness
# ---------------------------------------------------------------------------

def _decades(lo: float, hi: float) -> float:
    return float(np.log10(hi / lo))


def tightness(pce: dict, tls: dict) -> dict:
    zm = pce["zone_map"]
    periods = np.asarray(tls["periods"], dtype=float)
    n = int(periods.size)
    out = {"tls_trial_periods": n,
           "tls_period_range": [float(periods.min()), float(periods.max())]}
    for name in ("zone1", "zone2"):
        z = zm[name]
        inside = int(np.sum((periods >= z["period_min"]) & (periods <= z["period_max"])))
        out[f"{name}_trial_periods_inside"] = inside
        out[f"{name}_fraction_of_trial_periods_inside"] = inside / n
        out[f"{name}_width_decades"] = {
            k: _decades(z[f"{k}_min"], z[f"{k}_max"])
            for k in ("period", "duration", "depth")
        }
    out["depth_floor"] = {"pce": float(zm["zone1"]["depth_min"]),
                          "tls_default": TLS_DEFAULT_DEPTH_FLOOR,
                          "pce_over_tls": float(zm["zone1"]["depth_min"]) / TLS_DEFAULT_DEPTH_FLOOR}
    out["note"] = ("A fraction near 1.0 means PCE's period bounds remove almost none of "
                   "TLS's search grid. TLS's duration window per period is not saved "
                   "by the runner, so duration tightness is reported as zone widths only.")
    return out


# ---------------------------------------------------------------------------
# Diagnostics
# ---------------------------------------------------------------------------

def diagnostics(pce: dict, tls: dict, cont: dict, checks: list[dict],
                sde_min: float, odd_even_max: float) -> list[dict]:
    zm = pce["zone_map"]
    bf = tls["best_fit"]
    period = float(bf["period"])
    found: list[dict] = []

    if not (np.isfinite(float(bf["SDE"])) and np.isfinite(float(bf["FAP"]))):
        found.append({"kind": "non_finite_score",
                      "detail": f"TLS SDE={bf['SDE']}, FAP={bf['FAP']} are not numbers"})
    elif float(bf["SDE"]) < sde_min:
        found.append({"kind": "low_sde", "detail": f"SDE {float(bf['SDE']):.2f} < {sde_min}"})

    oe = float(bf["odd_even_mismatch"])
    if not np.isfinite(oe):
        found.append({"kind": "odd_even_not_available",
                      "detail": "TLS gave no odd/even mismatch value"})
    elif oe > odd_even_max:
        found.append({"kind": "odd_even_mismatch",
                      "detail": f"odd/even depth differ by {oe:.2f} sigma (> {odd_even_max}); "
                                "possible eclipsing binary or period at half the true value"})

    for c in checks:
        if c["name"] == "same_baseline" and not c["ok"]:
            found.append({"kind": "baseline_mismatch",
                          "detail": f"PCE baseline {c['pce_days']:.2f} d vs TLS {c['tls_days']:.2f} d"})

    s = zm["stellar"]
    if _close(s["mass_msun"], KNOWN_MOCK_STELLAR[0], 1e-6) and \
            _close(s["radius_rsun"], KNOWN_MOCK_STELLAR[1], 1e-6):
        found.append({"kind": "suspect_stellar_data",
                      "detail": "stellar values equal the mock fixture values (M 1.03, R 1.13); "
                                "check the cache entry"})

    for key in ("period", "duration", "depth"):
        m = cont[key]["margin_decades"]
        if abs(m) <= BORDERLINE_DECADES:
            found.append({"kind": "borderline_margin",
                          "detail": f"{key} is within {BORDERLINE_DECADES} decades of a zone edge "
                                    f"(margin {m:+.3f})"})

    if any(cont[k]["zone"] == "miss" for k in ("period", "duration", "depth")):
        for ratio, label in zip(ALIAS_RATIOS, ALIAS_LABELS):
            cand = period * ratio
            zone = _classify(cand, (zm["zone1"]["period_min"], zm["zone1"]["period_max"]),
                             (zm["zone2"]["period_min"], zm["zone2"]["period_max"]))["zone"]
            found.append({"kind": "alias_candidate",
                          "detail": f"{label} the detected period = {cand:.4f} d, lies in {zone}"})
    return found


# ---------------------------------------------------------------------------
# Top level + reporting
# ---------------------------------------------------------------------------

def compare(pce: dict, tls: dict, sde_min: float = DEFAULT_SDE_MIN,
            fap_max: float = DEFAULT_FAP_MAX,
            odd_even_max: float = DEFAULT_ODD_EVEN_MAX_SIGMA) -> dict:
    checks = check_inputs(pce, tls)
    cont = containment(pce, tls)
    v, reason = verdict(cont, tls, sde_min, fap_max)
    bf = tls["best_fit"]
    return {
        "star_id": pce["star_id"],
        "verdict": v,
        "verdict_reason": reason,
        "thresholds": {"sde_min": sde_min, "fap_max": fap_max,
                       "odd_even_max_sigma": odd_even_max},
        "input_checks": checks,
        "tls_detection": {"period": float(bf["period"]), "SDE": float(bf["SDE"]),
                          "FAP": float(bf["FAP"]), "snr": bf.get("snr"),
                          "odd_even_mismatch": float(bf["odd_even_mismatch"])},
        "containment": cont,
        "tightness": tightness(pce, tls),
        "diagnostics": diagnostics(pce, tls, cont, checks, sde_min, odd_even_max),
        "pce_generated_at": pce["zone_map"].get("generated_at"),
        "stellar_fetch_timestamp": pce["zone_map"]["stellar"]["fetch_timestamp"],
    }


def console_line(res: dict) -> str:
    c = res["containment"]
    return (f"{res['star_id']}: {res['verdict'].upper()} | "
            f"period {c['period']['value']:.4f} d {c['period']['zone']} | "
            f"duration {c['duration']['value']:.2f} h {c['duration']['zone']} | "
            f"depth {c['depth']['value']:.2e} {c['depth']['zone']} | "
            f"SDE {res['tls_detection']['SDE']:.1f} FAP {res['tls_detection']['FAP']:.1e}")


def render_markdown(res: dict) -> str:
    c, t = res["containment"], res["tightness"]
    L = [f"# PCE vs TLS: {res['star_id']}", "",
         f"**Verdict: {res['verdict']}**"
         + (f" ({res['verdict_reason']})" if res["verdict_reason"] else ""), "",
         "## Containment", "",
         "| Quantity | TLS value | Result | Zone 1 range | Zone 2 range | Margin (decades) |",
         "|---|---|---|---|---|---|"]
    units = {"period": "d", "duration": "h", "depth": ""}
    for k in ("period", "duration", "depth"):
        r = c[k]
        L.append(f"| {k} | {r['value']:.4g} {units[k]} | {r['zone']} | "
                 f"{r['zone1_range'][0]:.4g} to {r['zone1_range'][1]:.4g} | "
                 f"{r['zone2_range'][0]:.4g} to {r['zone2_range'][1]:.4g} | "
                 f"{r['margin_decades']:+.3f} |")
    L += ["", f"Duration was checked using the {c['duration']['method']}.", "",
          "## Tightness", "",
          f"- TLS searched {t['tls_trial_periods']} trial periods "
          f"({t['tls_period_range'][0]:.3f} to {t['tls_period_range'][1]:.3f} d).",
          f"- Inside PCE Zone 1 period range: {t['zone1_trial_periods_inside']} "
          f"({t['zone1_fraction_of_trial_periods_inside']:.1%}).",
          f"- Inside PCE Zone 2 period range: {t['zone2_trial_periods_inside']} "
          f"({t['zone2_fraction_of_trial_periods_inside']:.1%}).",
          f"- Zone 1 width in decades: period {t['zone1_width_decades']['period']:.2f}, "
          f"duration {t['zone1_width_decades']['duration']:.2f}, "
          f"depth {t['zone1_width_decades']['depth']:.2f}.",
          f"- Depth floor: PCE {t['depth_floor']['pce']:.1e}, TLS default "
          f"{t['depth_floor']['tls_default']:.1e} ({t['depth_floor']['pce_over_tls']:.0f}x higher in PCE).",
          f"- {t['note']}", "", "## Input checks", ""]
    for ch in res["input_checks"]:
        L.append(f"- {ch['name']}: {'ok' if ch['ok'] else 'MISMATCH (' + ch['severity'] + ')'}")
    L += ["", "## Diagnostics", ""]
    L += [f"- {d['kind']}: {d['detail']}" for d in res["diagnostics"]] or ["- none"]
    L += ["", "## Assumptions", "",
          f"SDE >= {res['thresholds']['sde_min']}, FAP <= {res['thresholds']['fap_max']} and "
          f"odd/even <= {res['thresholds']['odd_even_max_sigma']} sigma are default thresholds "
          "that still need a primary-source citation.", ""]
    return "\n".join(L)


def parse_args(argv=None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Compare a PCE run file with a TLS run file.")
    p.add_argument("pce_json", type=Path)
    p.add_argument("tls_json", type=Path)
    p.add_argument("--sde-min", type=float, default=DEFAULT_SDE_MIN)
    p.add_argument("--fap-max", type=float, default=DEFAULT_FAP_MAX)
    p.add_argument("--odd-even-max", type=float, default=DEFAULT_ODD_EVEN_MAX_SIGMA)
    p.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return p.parse_args(argv)


def main(argv=None) -> int:
    args = parse_args(argv)
    res = compare(load_run(args.pce_json), load_run(args.tls_json),
                  args.sde_min, args.fap_max, args.odd_even_max)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    base = args.output_dir / res["star_id"]
    base.with_suffix(".json").write_text(json.dumps(res, indent=2))
    base.with_suffix(".md").write_text(render_markdown(res))
    print(console_line(res))
    print(f"  Written to: {base.with_suffix('.json')} and {base.with_suffix('.md')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
