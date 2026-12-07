"""
make_report.py — Build one Markdown report from a finished run folder.

Reads, from data/star_runs/<star>/:
    fetch_result.json   which sector was downloaded and how it was flattened
    tls/<star>.json     what TLS searched and found
    pce/<star>.json     the zones PCE predicted, and the stellar values used
    compare/<star>.json the containment and tightness comparison
    run_log.json        step timings and the commands that were run

Returns the report as Markdown text; run_star.py saves it. Uses only the
standard library, so it runs in either venv. Can also be run alone on a
working folder, printing the report:
    python experiments/make_report.py <folder>
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

# Extra explanation, shown only when the result needs one.
VERDICT_NOTE = {
    "fail": ("At least one measure lies outside both of PCE's zones. Either PCE's limits "
             "are too tight for this star, or TLS's signal is not a planet. The "
             "diagnostics section lists the likely reasons."),
    "inconclusive": ("TLS did not find a signal it is confident in, so PCE cannot be "
                     "checked against it. This result says nothing about PCE."),
}

MEASURES = (("period", "orbit time"), ("duration", "dip length"), ("depth", "dip depth"))

# Plain-English meaning of each TLS score, shown in the report.
SCORE_EXPLAINED = (
    "**SDE** (signal detection efficiency) measures how far TLS's best signal stands "
    "above background noise. TLS's own guideline treats values of about 9 or more as "
    "a clear detection. Values are unitless."
    "\n\n"
    "**FAP** (false alarm probability) is the estimated chance that a signal this "
    "strong would appear in pure noise. Smaller is better; 0.01 means a 1% chance."
    "\n\n"
    "**Odd/even mismatch** compares the depth of alternate dips. A large mismatch "
    "suggests the signal is an eclipsing binary star, not a planet."
)


def _load(path: Path) -> dict:
    return json.loads(path.read_text())


def _fmt(x, nd=3) -> str:
    """Format a number for the report; falls back to the raw text if it isn't numeric."""
    try:
        v = float(x)
    except (TypeError, ValueError):
        return str(x)
    if v != 0 and (abs(v) < 1e-3 or abs(v) >= 1e4):
        return f"{v:.3e}"
    return f"{v:.{nd}f}"


def _sector_text(sectors: list[int], chosen: int) -> str:
    others = [s for s in sectors if s != chosen]
    return (f"sector {chosen} (the star was observed in {len(sectors)} sectors; "
            f"{len(others)} others were not used)")


def _scope(names: list[str]) -> str:
    """'all 3 measures (...)', 'these 2 measures (...)', 'only dip length' or 'none'."""
    if not names:
        return "none"
    if len(names) == len(MEASURES):
        return f"all 3 measures ({names[0]}, {names[1]} and {names[2]})"
    if len(names) == 1:
        return f"only {names[0]}"
    return f"these {len(names)} measures ({' and '.join(names)})"


def _zone_lines(cont: dict) -> list[str]:
    by_zone = {"zone1": [], "zone2": [], "miss": []}
    for key, label in MEASURES:
        by_zone[cont[key]["zone"]].append(label)
    lines = [f"- **Inside PCE's narrow zone (Zone 1):** {_scope(by_zone['zone1'])}",
             f"- **Inside the wider buffer zone (Zone 2) but not the narrow one:** "
             f"{_scope(by_zone['zone2'])}"]
    if by_zone["miss"]:
        lines.append(f"- **Outside both zones:** {_scope(by_zone['miss'])}")
    return lines


def build_report(run_dir: Path, run_info: dict | None = None) -> str:
    """Build the report text from a run's working folder.

    run_info: optional dict with "steps" (name, seconds, returncode),
    "started_at" and "finished_at".
    """
    run_dir = Path(run_dir)
    fetch = _load(run_dir / "fetch_result.json")
    star = fetch["star_id"]
    tls = _load(run_dir / "tls" / f"{star}.json")
    pce = _load(run_dir / "pce" / f"{star}.json")
    cmp_ = _load(run_dir / "compare" / f"{star}.json")
    log = run_info or {}

    zm = pce["zone_map"]
    s = zm["stellar"]
    z1, z2 = zm["zone1"], zm["zone2"]
    bf = tls["best_fit"]
    cont = cmp_["containment"]
    tight = cmp_["tightness"]
    fl = fetch.get("flatten", {})
    v = cmp_["verdict"]

    L: list[str] = []
    L += [f"# Report: {star}", ""]

    # -- at a glance
    L += ["## At a glance", ""]
    L += [f"- **Verdict:** {v.upper()}",
          f"- **TLS best orbit time:** {_fmt(bf['period'])} days",
          f"- **TLS confidence (SDE):** {_fmt(bf['SDE'], 1)}",
          f"- **Data used:** sector {fetch['sector']}, {_fmt(fetch['baseline_days'], 2)} days",
          ""]

    # -- what this means
    L += ["## What this means", ""]
    L += _zone_lines(cont) + [""]
    if v in VERDICT_NOTE:
        L += [VERDICT_NOTE[v], ""]
    if cmp_.get("verdict_reason"):
        L += [f"Reason: {cmp_['verdict_reason']}", ""]
    L += [f"In plain terms, PCE predicted that a planet around this star could have an "
          f"orbit between {_fmt(z1['period_min'], 2)} and {_fmt(z1['period_max'], 1)} days, "
          f"and TLS found one at {_fmt(bf['period'], 2)} days. That {'lies' if cont['period']['zone'] != 'miss' else 'does not lie'} "
          f"inside PCE's range.", ""]
    L += ["What this does not show: PCE does not make TLS faster in its current form, "
          "because PCE's zones cover almost all of the period range TLS already searches "
          "(see *Tightness* below).", ""]

    # -- about the star and data
    L += ["## About the star and data", ""]
    L += [f"- **Star:** {star}",
          f"- **Mass:** {_fmt(s['mass_msun'], 3)} solar masses "
          f"(uncertainty −{_fmt(s['mass_err_lo_msun'], 3)} / +{_fmt(s['mass_err_hi_msun'], 3)})",
          f"- **Radius:** {_fmt(s['radius_rsun'], 3)} solar radii "
          f"(uncertainty −{_fmt(s['radius_err_lo_rsun'], 3)} / +{_fmt(s['radius_err_hi_rsun'], 3)})",
          f"- **Stellar values from:** {zm.get('catalog_source', 'unknown')}, "
          f"fetched {s.get('fetch_timestamp', 'unknown')}",
          f"- **Telescope data:** {_sector_text(fetch['sectors_available'], fetch['sector'])}",
          f"- **Data points after cleaning:** {fetch.get('n_points_flat', 'unknown')}",
          ""]

    # -- about the flattening
    L += ["## About the data cleaning (flattening)", ""]
    L += ["Stars drift slowly in brightness, and planet dips are short, so the slow drift "
          "is removed first. This is the step that most affected the results on earlier "
          "runs.", ""]
    L += [f"- **Method:** {fl.get('method', 'unknown')} filter",
          f"- **Window length:** {_fmt(fl.get('window_days', 'unknown'), 2)} days "
          "(the filter looks at this much data at a time)",
          f"- **Flare points removed:** {fl.get('flare_points_removed', 'unknown')} "
          "(sudden brief brightenings, not dips)",
          f"- **Points that could not be used:** {fl.get('points_unusable', 'unknown')}",
          ""]

    # -- about PCE
    L += ["## About PCE", ""]
    L += ["PCE does not look at the light curve. It uses only the star's mass and radius, "
          "plus the length of the data, and applies physical limits to say which orbits, "
          "dip lengths and dip depths a planet could have around this star.", ""]
    L += [f"- **Zone 1 (narrow):** orbit {_fmt(z1['period_min'], 2)} to {_fmt(z1['period_max'], 2)} days; "
          f"dip length {_fmt(z1['duration_min'], 2)} to {_fmt(z1['duration_max'], 2)} hours; "
          f"dip depth {_fmt(z1['depth_min'], 5)} to {_fmt(z1['depth_max'], 4)}",
          f"- **Zone 2 (wide):** orbit {_fmt(z2['period_min'], 2)} to {_fmt(z2['period_max'], 2)} days; "
          f"dip length {_fmt(z2['duration_min'], 2)} to {_fmt(z2['duration_max'], 2)} hours; "
          f"dip depth {_fmt(z2['depth_min'], 5)} to {_fmt(z2['depth_max'], 4)}",
          f"- **Monte Carlo:** {zm.get('n_samples', 'unknown')} random draws of the star's values "
          f"(seed {zm.get('seed', 'unknown')}, so the result repeats exactly)",
          f"- **Data length used:** {_fmt(zm.get('observation_baseline_days'), 2)} days",
          f"- **Minimum transits:** {zm.get('min_transits', 'unknown')} "
          "(a planet must dip this many times in the data to be considered)",
          f"- **Shallowest dip considered:** {_fmt(zm.get('min_transit_depth'), 5)}",
          ""]

    # -- about TLS
    L += ["## About TLS", ""]
    L += ["TLS is an existing, widely used planet-search tool. It tries many possible orbit "
          "times and dip shapes, and reports the best match.", ""]
    rp = tls.get("run_params", {})
    cost = tls.get("cost", {})
    L += [f"- **Orbit times tried:** {cost.get('period_grid_size', 'unknown')} "
          f"(from {_fmt(tls['periods'][0] if tls.get('periods') else 'unknown', 3)} "
          f"to {_fmt(tls['periods'][-1] if tls.get('periods') else 'unknown', 2)} days)",
          f"- **Stellar values given to TLS:** mass {_fmt(rp.get('M_star'), 3)}, "
          f"radius {_fmt(rp.get('R_star'), 3)} (these set its search range)",
          f"- **Best orbit time:** {_fmt(bf['period'], 4)} days "
          f"(±{_fmt(bf.get('period_uncertainty'), 4)})",
          f"- **Dip length:** {_fmt(bf['duration_days'] * 24, 2)} hours",
          f"- **Dip depth:** {_fmt(1 - bf['depth'], 5)} (flux drop at the bottom of the dip)",
          f"- **Number of dips found:** {bf.get('transit_count', 'unknown')}",
          f"- **Signal-to-noise (SNR):** {_fmt(bf.get('snr'), 1)}",
          f"- **Time taken:** {_fmt(cost.get('wall_time_seconds'), 1)} seconds",
          "", SCORE_EXPLAINED, "",
          f"- **SDE:** {_fmt(bf['SDE'], 2)}",
          f"- **FAP:** {_fmt(bf['FAP'], 2)}",
          f"- **Odd/even mismatch:** {_fmt(bf['odd_even_mismatch'], 2)} sigma",
          ""]

    # -- comparison details
    L += ["## Comparison in detail", ""]
    L += ["| Measure | TLS value | Result | Narrow zone | Wide zone | Margin (decades) |",
          "|---|---|---|---|---|---|"]
    units = {"period": "days", "duration": "hours", "depth": ""}
    for k in ("period", "duration", "depth"):
        r = cont[k]
        L.append(f"| {k} | {_fmt(r['value'], 4)} {units[k]} | {r['zone']} | "
                 f"{_fmt(r['zone1_range'][0], 4)} to {_fmt(r['zone1_range'][1], 4)} | "
                 f"{_fmt(r['zone2_range'][0], 4)} to {_fmt(r['zone2_range'][1], 4)} | "
                 f"{_fmt(r['margin_decades'], 3)} |")
    L += ["", "The margin is how far the signal sits from the nearest zone edge, on a "
          "logarithmic scale. Positive means inside; the closer to zero, the closer to "
          "the edge.", ""]
    L += ["### Tightness (does PCE shrink TLS's search?)", ""]
    L += [f"- TLS tried {tight['tls_trial_periods']} orbit times.",
          f"- {tight['zone1_trial_periods_inside']} of these ({_fmt(tight['zone1_fraction_of_trial_periods_inside'] * 100, 1)}%) "
          "fall inside PCE's narrow zone.",
          f"- Depth limit: PCE ignores dips shallower than {_fmt(tight['depth_floor']['pce'], 5)}; "
          f"TLS's default goes down to {_fmt(tight['depth_floor']['tls_default'], 5)}.",
          "- A value near 100% means PCE removes almost nothing from TLS's search. "
          "This is the current result for every star tested.",
          ""]

    # -- input checks and diagnostics
    L += ["## Input checks", ""]
    for c in cmp_.get("input_checks", []):
        state = "ok" if c["ok"] else f"MISMATCH ({c['severity']})"
        L.append(f"- {c['name']}: {state}")
    L.append("")
    L += ["## Warnings and diagnostics", ""]
    diags = cmp_.get("diagnostics", [])
    L += [f"- **{d['kind']}:** {d['detail']}" for d in diags] or ["- None."]
    L += [""]

    # -- thresholds
    th = cmp_.get("thresholds", {})
    L += ["## Thresholds used", ""]
    L += [f"- SDE at least {th.get('sde_min')}, FAP at most {th.get('fap_max')}, "
          f"odd/even mismatch at most {th.get('odd_even_max_sigma')} sigma.",
          "- These are defaults and still need a published source before they are "
          "treated as settled.",
          ""]

    # -- run info
    L += ["## Run information", ""]
    if log.get("steps"):
        L += ["| Step | Seconds | Exit code |", "|---|---|---|"]
        L += [f"| {st['name']} | {st['seconds']} | {st['returncode']} |" for st in log["steps"]]
        L += [""]
    L += [f"- **Started:** {log.get('started_at', 'unknown')}",
          f"- **Finished:** {log.get('finished_at', 'unknown')}",
          ""]
    return "\n".join(L)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("usage: make_report.py <run working folder>", file=sys.stderr)
        sys.exit(2)
    print(build_report(Path(sys.argv[1])))
