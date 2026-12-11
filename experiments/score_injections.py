"""
score_injections.py — Score the injection test: did TLS find each fake planet,
and did PCE keep or reject it?

    .venv/bin/python experiments/score_injections.py \
        data/injections/TIC_4328_sector38

Takes the folder inject_transits.py wrote. For each fake planet it:
  1. Runs TLS on that planet's light curve (run_tls_standalone.py, in .venv-tls),
     unless a saved result is already there. Each run takes about a minute or two,
     so the full 100 planets takes a couple of hours. Results are saved as it
     goes, so you can stop and run the same command again to carry on.
  2. Decides whether TLS FOUND the planet: TLS's best period is within 1% of the
     injected period. A period at about half or double the injected one is
     counted separately and does NOT count as found.
  3. Checks whether PCE's zones contain the planet. This uses the INJECTED values
     (period, dip length, dip depth), which we know exactly. The same check on the
     values TLS measured is reported beside it.
     Zone 1 = narrow zone, Zone 2 = wide buffer zone, "miss" = outside both
     on at least one of the three measures.

Pass rules (agreed before running; each number is an ASSUMPTION with no
published source):
  physical planets that TLS found: at least 95% must be inside PCE's zones
  unphysical planets that TLS found: 100% must be a miss in PCE's zones
Planets TLS did not find are reported separately and count for or against
nothing. If only some planets were run (--only), the result is shown as
PARTIAL and no pass or fail is declared.

Output: ONE report per star, summary.md, inside the injection folder. It holds the
results, the star and run settings, PCE's zones, and one row per fake planet (what was
injected, what TLS found, where PCE's zones put it). Nothing else is needed afterwards.

When all planets have been scored, everything except summary.md is deleted: the injected
light curves (inj_*.fits), the per-planet TLS outputs (tls/), manifest.csv, scores.csv,
summary.json, settings.json and pce_zones.json. Use --keep-files to keep them. A PARTIAL
run (--only) deletes nothing, so you can carry on later.
Runs in .venv (numpy only); TLS itself runs in .venv-tls through a subprocess.
"""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_pce_tls import containment  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments"
DEFAULT_PY_TLS = ROOT / ".venv-tls" / "bin" / "python"

# --- Assumptions (agreed, but no published source) ---
PERIOD_TOLERANCE = 0.01        # TLS "found" it if its period is within 1%
PHYSICAL_KEPT_MIN = 0.95       # share of found physical planets PCE must keep
UNPHYSICAL_MISS_MIN = 1.0      # share of found unphysical planets PCE must reject

# What is deleted once a star is fully scored (all of it is in summary.md).
INJECTED_GLOB = "inj_*.fits"
CLEANUP_DIRS = ("tls",)
CLEANUP_FILES = ("manifest.csv", "scores.csv", "summary.json", "settings.json", "pce_zones.json")
REPORT_NAME = "summary.md"

SCORE_COLUMNS = [
    "planet_id", "group", "kind", "period_injected", "duration_hours_injected",
    "duration_in_tls_range", "depth_injected", "tls_period", "tls_duration_hours", "tls_depth", "tls_sde",
    "tls_snr", "period_ratio", "match", "pce_zone_injected", "pce_missed_injected",
    "pce_zone_tls_values", "pce_missed_tls_values", "tls_seconds",
]


# ---------------------------------------------------------------------------
# Pure helpers
# ---------------------------------------------------------------------------

def match_type(period_tls: float, period_injected: float, tol: float = PERIOD_TOLERANCE) -> str:
    """'match', 'half', 'double' or 'other' (also 'other' if TLS gave no number)."""
    if not (np.isfinite(period_tls) and period_tls > 0):
        return "other"
    ratio = period_tls / period_injected
    if abs(ratio - 1.0) <= tol:
        return "match"
    if abs(ratio / 2.0 - 1.0) <= tol:
        return "double"
    if abs(ratio / 0.5 - 1.0) <= tol:
        return "half"
    return "other"


def zone_check(pce: dict, period: float, duration_hours: float, depth: float):
    """Where a (period, dip length, dip depth) falls in PCE's zones.

    Returns (overall, missed): overall is 'zone1', 'zone2' or 'miss'; missed
    lists which measures are outside Zone 2. Uses the same rules as
    compare_pce_tls.py.
    """
    tls_like = {"best_fit": {"period": float(period), "duration_days": duration_hours / 24.0,
                             "depth": 1.0 - float(depth)}}
    cont = containment(pce, tls_like)
    zones = {k: cont[k]["zone"] for k in ("period", "duration", "depth")}
    missed = [k for k, z in zones.items() if z == "miss"]
    if missed:
        return "miss", missed
    return ("zone1" if all(z == "zone1" for z in zones.values()) else "zone2"), []


def score_planet(row: dict, tls: dict, pce: dict, tol: float = PERIOD_TOLERANCE) -> dict:
    """One manifest row + its TLS result -> one scored row."""
    p_inj = float(row["period_days"])
    dur_inj = float(row["duration_hours"])
    depth_inj = float(row["depth_injected"])
    bf = tls["best_fit"]
    p_tls = float(bf["period"])
    dur_tls = float(bf["duration_days"]) * 24.0
    depth_tls = 1.0 - float(bf["depth"])

    zone_inj, missed_inj = zone_check(pce, p_inj, dur_inj, depth_inj)
    if all(np.isfinite([p_tls, dur_tls, depth_tls])) and p_tls > 0 and dur_tls > 0 and depth_tls > 0:
        zone_tls, missed_tls = zone_check(pce, p_tls, dur_tls, depth_tls)
    else:
        zone_tls, missed_tls = "n/a", []
    return {
        "planet_id": int(row["planet_id"]), "group": row["group"], "kind": row["kind"],
        "period_injected": p_inj, "duration_hours_injected": dur_inj,
        "duration_in_tls_range": row.get("duration_inside_tls_range", ""),
        "depth_injected": depth_inj, "tls_period": p_tls, "tls_duration_hours": dur_tls,
        "tls_depth": depth_tls, "tls_sde": float(bf["SDE"]), "tls_snr": bf.get("snr"),
        "period_ratio": (p_tls / p_inj) if np.isfinite(p_tls) else float("nan"),
        "match": match_type(p_tls, p_inj, tol),
        "pce_zone_injected": zone_inj, "pce_missed_injected": "+".join(missed_inj),
        "pce_zone_tls_values": zone_tls, "pce_missed_tls_values": "+".join(missed_tls),
        "tls_seconds": tls.get("cost", {}).get("wall_time_seconds", ""),
    }


def summarize(scores: list[dict], n_total: int,
              physical_min: float = PHYSICAL_KEPT_MIN,
              unphysical_min: float = UNPHYSICAL_MISS_MIN) -> dict:
    """Counts and the two pass rules. A partial run gets no pass or fail."""
    def grp(group):
        return [s for s in scores if s["group"] == group]

    out: dict = {"n_planets_total": n_total, "n_scored": len(scores),
                 "complete": len(scores) == n_total}
    for group in ("physical", "unphysical"):
        rows = grp(group)
        found = [s for s in rows if s["match"] == "match"]
        out[group] = {
            "scored": len(rows), "found_by_tls": len(found),
            "not_found": len(rows) - len(found),
            "half_period": sum(s["match"] == "half" for s in rows),
            "double_period": sum(s["match"] == "double" for s in rows),
            "pce_inside_injected": sum(s["pce_zone_injected"] != "miss" for s in found),
            "pce_miss_injected": sum(s["pce_zone_injected"] == "miss" for s in found),
            "pce_inside_tls_values": sum(s["pce_zone_tls_values"] not in ("miss", "n/a") for s in found),
            "pce_miss_tls_values": sum(s["pce_zone_tls_values"] == "miss" for s in found),
        }
    out["unphysical_by_kind"] = {
        kind: {"found": sum(s["match"] == "match" for s in scores if s["kind"] == kind),
               "pce_miss_injected": sum(s["pce_zone_injected"] == "miss" for s in scores
                                        if s["kind"] == kind and s["match"] == "match")}
        for kind in ("deep", "long")}

    ph, un = out["physical"], out["unphysical"]
    ph_frac = ph["pce_inside_injected"] / ph["found_by_tls"] if ph["found_by_tls"] else None
    un_frac = un["pce_miss_injected"] / un["found_by_tls"] if un["found_by_tls"] else None
    out["physical_kept_fraction"] = ph_frac
    out["unphysical_rejected_fraction"] = un_frac
    # The same two rules, using what TLS measured (the numbers the real pipeline gives PCE).
    ph_frac_t = ph["pce_inside_tls_values"] / ph["found_by_tls"] if ph["found_by_tls"] else None
    un_frac_t = un["pce_miss_tls_values"] / un["found_by_tls"] if un["found_by_tls"] else None
    out["physical_kept_fraction_tls_values"] = ph_frac_t
    out["unphysical_rejected_fraction_tls_values"] = un_frac_t
    # How many planets have a dip length TLS can try at all, and how many of those it found.
    out["tls_range"] = {
        group: {flag: {"planets": sum(s["group"] == group and s.get("duration_in_tls_range") == flag
                                      for s in scores),
                       "found": sum(s["group"] == group and s.get("duration_in_tls_range") == flag
                                    and s["match"] == "match" for s in scores)}
                for flag in ("yes", "no")}
        for group in ("physical", "unphysical")}

    def rule(frac, minimum):
        if not out["complete"]:
            return "PARTIAL (not a valid test result)"
        if frac is None:
            return "NOT TESTABLE (TLS found none of this group)"
        return "PASS" if frac >= minimum - 1e-12 else "FAIL"

    out["rule_physical"] = rule(ph_frac, physical_min)
    out["rule_unphysical"] = rule(un_frac, unphysical_min)
    out["rule_physical_tls_values"] = rule(ph_frac_t, physical_min)
    out["rule_unphysical_tls_values"] = rule(un_frac_t, unphysical_min)
    out["thresholds"] = {"period_tolerance": PERIOD_TOLERANCE,
                         "physical_kept_min": physical_min,
                         "unphysical_miss_min": unphysical_min,
                         "note": "Assumptions; none has a published source."}
    return out


def _pct(x):
    return "n/a" if x is None else f"{100 * x:.1f}%"


def _cell(v) -> str:
    if v is None or v == "":
        return ""
    if isinstance(v, float):
        return "nan" if v != v else f"{v:.5g}"
    return str(v)


def _table(header: list[str], rows: list[list]) -> list[str]:
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    out += ["| " + " | ".join(_cell(c) for c in r) + " |" for r in rows]
    return out


RUN_DETAIL_FIELDS = [
    ("Source light curve file", "source_lightcurve"),
    ("Source file SHA-256", "source_sha256"),
    ("Data points", "n_points"),
    ("Observation length (days)", "baseline_days"),
    ("Random seed", "seed"),
    ("Physical planets injected", "n_physical"),
    ("Unphysical planets injected", "n_unphysical"),
    ("Shortest injected period (days)", "p_min_days"),
    ("Longest injected period (days)", "p_max_days"),
    ("Star mass (solar masses)", "stellar_mass_msun"),
    ("Star radius (solar radii)", "stellar_radius_rsun"),
    ("Transit-model software (batman) version", "batman_version"),
]


def summ_tls_range(scores: list[dict]) -> dict:
    return summarize(scores, len(scores))["tls_range"]


def _detail_sections(settings: dict, pce: dict, scores: list[dict], manifest: list[dict]) -> list[str]:
    """Everything that would otherwise only live in the files deleted after scoring."""
    lines: list[str] = []
    if settings:
        lines += ["", "## Star and run details"]
        for label, key in RUN_DETAIL_FIELDS:
            if key in settings:
                value = settings[key]
                if key == "source_lightcurve":
                    value = Path(str(value)).name
                lines.append(f"- {label}: {_cell(value)}")
        lines += ["", "Assumptions used when building the fake planets (none has a published source):"]
        for key, value in settings.get("assumptions", {}).items():
            lines.append(f"- {key}: {value}")
    reach = (settings or {}).get("tls_reach")
    if reach:
        lines += ["", "## TLS's own limits on this star", "",
                  "TLS (as run_tls_standalone.py calls it) only tries periods from "
                  f"{_cell(reach.get('tls_period_min_days'))} to {_cell(reach.get('tls_period_max_days'))} "
                  "days, and for each period only dip lengths between a floor and a ceiling. "
                  "A dip outside that range cannot be measured at its true length. The fake planets "
                  "start above TLS's shortest period.", ""]
        lines += _table(["Period (d)", "TLS floor (h)", "TLS ceiling (h)", "PCE widest zone (h)"],
                        [[d["period_days"], d["tls_floor_hours"], d["tls_ceiling_hours"],
                          d["pce_widest_hours"]] for d in reach.get("duration_limits", [])])
        rng_long = reach.get("long_planet_period_range_days")
        lines += ["", "- 'Long' unphysical planets (dip at least 10% longer than PCE's widest zone, "
                  "but inside TLS's ceiling): "
                  + (f"{(settings or {}).get('n_long_planets')} planets with periods "
                     f"{_cell(rng_long[0])} to {_cell(rng_long[1])} days."
                     if rng_long else "none, because on no period can a dip be both longer than "
                     "PCE allows and inside what TLS can measure on this star.")]
        tr = summ_tls_range(scores)
        lines += ["", "Planets whose injected dip length is inside TLS's range for their period "
                  "(planets / found by TLS):", ""]
        lines += _table(["Group", "Inside TLS range", "Outside TLS range"],
                        [[g.capitalize(), f"{tr[g]['yes']['planets']} / {tr[g]['yes']['found']}",
                          f"{tr[g]['no']['planets']} / {tr[g]['no']['found']}"]
                         for g in ("physical", "unphysical")])
    if pce:
        rp = pce.get("run_params", {})
        lines += ["", "## PCE zones used", "",
                  f"PCE was run with an observation length of {_cell(rp.get('observation_baseline_days'))} "
                  f"days and at least {_cell(rp.get('min_transits'))} transits. "
                  "Dip length is in hours; dip depth is a fraction of the star's light.", ""]
        zrows = []
        for name in ("zone1", "zone2"):
            z = pce.get("zone_map", {}).get(name)
            if z:
                zrows.append([name[:-1].capitalize() + " " + name[-1],
                              z.get("period_min"), z.get("period_max"),
                              z.get("duration_min"), z.get("duration_max"),
                              z.get("depth_min"), z.get("depth_max")])
        lines += _table(["Zone", "Period min (d)", "Period max (d)", "Dip length min (h)",
                         "Dip length max (h)", "Depth min", "Depth max"], zrows)
    secs = [float(s["tls_seconds"]) for s in scores
            if isinstance(s.get("tls_seconds"), (int, float))]
    if secs:
        lines += ["", "## TLS time",
                  f"- Total over {len(secs)} planets: {sum(secs) / 60:.1f} minutes",
                  f"- Average per planet: {sum(secs) / len(secs):.1f} seconds "
                  f"(longest {max(secs):.1f} seconds)"]
    lines += ["", "## All planets: what TLS found and where PCE puts it", "",
              "Injected values are the true ones. `match` is match, half, double or other. "
              "Zone columns are zone1, zone2 or miss; the `missed` columns say which "
              "measures were outside both zones.", ""]
    lines += _table(SCORE_COLUMNS, [[s.get(c) for c in SCORE_COLUMNS] for s in scores])
    if manifest:
        cols = ["planet_id", "t0_btjd", "radius_ratio", "a_over_rs", "impact_parameter",
                "inclination_deg", "n_transits_in_data", "max_physical_duration_hours",
                "duration_ratio", "pce_duration_max_hours", "tls_duration_floor_hours",
                "tls_duration_ceiling_hours"]
        lines += ["", "## How each fake planet was built", ""]
        lines += _table(cols, [[r.get(c) for c in cols] for r in manifest])
    return lines


def render_markdown(star: str, sector, summ: dict, scores: list[dict],
                    settings: dict | None = None, pce: dict | None = None,
                    manifest: list[dict] | None = None, files_note: str | None = None) -> str:
    ph, un = summ["physical"], summ["unphysical"]
    th = summ["thresholds"]
    lines = [
        f"# Injection test: {star}, sector {sector}", "",
        "## At a glance",
        f"- Planets scored: {summ['n_scored']} of {summ['n_planets_total']}"
        + ("" if summ["complete"] else "  (PARTIAL: no pass or fail is declared)"),
        f"- Physical planets, rule (at least {100 * th['physical_kept_min']:.0f}% kept by PCE), "
        f"on the injected (true) values: **{summ['rule_physical']}**",
        f"- Unphysical planets, rule ({100 * th['unphysical_miss_min']:.0f}% rejected by PCE), "
        f"on the injected (true) values: **{summ['rule_unphysical']}**",
        f"- Physical planets, same rule, on the values TLS measured (what the real pipeline "
        f"gives PCE): **{summ['rule_physical_tls_values']}**",
        f"- Unphysical planets, same rule, on the values TLS measured: "
        f"**{summ['rule_unphysical_tls_values']}**", "",
        "## What was counted",
        f"- TLS \"found\" a planet if its best period was within "
        f"{100 * th['period_tolerance']:.0f}% of the injected period.",
        "- \"Inside PCE's zones\" means period, dip length and dip depth are all inside "
        "Zone 1 or Zone 2. \"Miss\" means at least one is outside both.",
        "- The first two rules use the injected (true) values. The last two use the period, "
        "dip length and dip depth that TLS measured, which is all PCE sees in a real run. "
        "Planets TLS did not find count for or against nothing.", "",
        "## Results", "",
        "| Group | Scored | TLS found | TLS missed | Half / double period | PCE inside | PCE miss |",
        "|---|---|---|---|---|---|---|",
        f"| Physical | {ph['scored']} | {ph['found_by_tls']} | {ph['not_found']} | "
        f"{ph['half_period']} / {ph['double_period']} | {ph['pce_inside_injected']} | {ph['pce_miss_injected']} |",
        f"| Unphysical | {un['scored']} | {un['found_by_tls']} | {un['not_found']} | "
        f"{un['half_period']} / {un['double_period']} | {un['pce_inside_injected']} | {un['pce_miss_injected']} |",
        "", f"Physical planets kept by PCE: {_pct(summ['physical_kept_fraction'])} of those TLS found.",
        f"Unphysical planets rejected by PCE: {_pct(summ['unphysical_rejected_fraction'])} of those TLS found.", "",
        "Unphysical planets by kind (found by TLS / rejected by PCE):",
    ]
    for kind, d in summ["unphysical_by_kind"].items():
        lines.append(f"- {kind}: {d['found']} / {d['pce_miss_injected']}")
    lines += ["", f"Same check using the values TLS measured: physical planets kept "
              f"{_pct(summ['physical_kept_fraction_tls_values'])}, unphysical planets rejected "
              f"{_pct(summ['unphysical_rejected_fraction_tls_values'])} (of those TLS found).",
              f"- Physical: {ph['pce_inside_tls_values']} inside, {ph['pce_miss_tls_values']} miss",
              f"- Unphysical: {un['pce_inside_tls_values']} inside, {un['pce_miss_tls_values']} miss"]

    bad_ph = [s for s in scores if s["group"] == "physical" and s["match"] == "match"
              and s["pce_zone_injected"] == "miss"]
    bad_un = [s for s in scores if s["group"] == "unphysical" and s["match"] == "match"
              and s["pce_zone_injected"] != "miss"]
    for title, rows in (("Physical planets TLS found but PCE rejected", bad_ph),
                        ("Unphysical planets TLS found but PCE kept", bad_un)):
        lines += ["", f"## {title}"]
        if not rows:
            lines.append("None.")
            continue
        lines += ["", "| Planet | Period (d) | Dip length (h) | Dip depth | Outside zones on |",
                  "|---|---|---|---|---|"]
        for s in rows:
            lines.append(f"| {s['planet_id']} | {s['period_injected']:.4g} | "
                         f"{s['duration_hours_injected']:.3g} | {s['depth_injected']:.3g} | "
                         f"{s['pce_missed_injected'] or 'none'} |")
    lines += _detail_sections(settings or {}, pce or {}, scores, manifest or [])
    lines += ["", "## What this does not show",
              "- It covers one star. A pass here says PCE behaved on this star, not in general.",
              "- Every threshold above is an assumption without a published source.",
              "- The fake planets use circular orbits and one fixed limb-darkening value, so "
              "real planets with other shapes are not covered."]
    if files_note:
        lines += ["", "## Files", files_note]
    lines.append("")
    return "\n".join(lines)


def write_scores(path: Path, scores: list[dict]) -> None:
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=SCORE_COLUMNS)
        w.writeheader()
        for s in scores:
            w.writerow({k: (f"{s[k]:.8g}" if isinstance(s.get(k), float) else s.get(k, ""))
                        for k in SCORE_COLUMNS})


# ---------------------------------------------------------------------------
# Running TLS and the whole job
# ---------------------------------------------------------------------------

def default_runner(cmd: list[str]) -> int:
    return subprocess.run(cmd).returncode


def tls_result_path(folder: Path, star: str, planet_file: str) -> Path:
    return folder / "tls" / Path(planet_file).stem / f"{star}.json"


def parse_only(text: str | None) -> set[int] | None:
    if not text:
        return None
    try:
        return {int(x) for x in text.split(",") if x.strip()}
    except ValueError:
        raise ValueError(f"--only must be a comma-separated list of planet numbers, got {text!r}")


def clean_up(folder: Path) -> tuple[int, list[str]]:
    """Delete the injected light curves and every intermediate file; keep the report.

    Only the known names are touched, never the whole folder. Returns
    (number of light curves deleted, list of things that could not be deleted).
    """
    folder = Path(folder)
    removed, problems = 0, []
    for path in sorted(folder.glob(INJECTED_GLOB)):
        try:
            path.unlink()
            removed += 1
        except OSError as exc:
            problems.append(f"{path.name} ({exc})")
    for name in CLEANUP_DIRS:
        if (folder / name).is_dir():
            try:
                shutil.rmtree(folder / name)
            except OSError as exc:
                problems.append(f"{name}/ ({exc})")
    for name in CLEANUP_FILES:
        if (folder / name).exists():
            try:
                (folder / name).unlink()
            except OSError as exc:
                problems.append(f"{name} ({exc})")
    return removed, problems


def run(folder: Path, only: set[int] | None = None, py_tls: Path = DEFAULT_PY_TLS,
        tol: float = PERIOD_TOLERANCE, runner=default_runner, keep_files: bool = False) -> dict:
    folder = Path(folder)
    for name in ("manifest.csv", "pce_zones.json", "settings.json"):
        if not (folder / name).exists():
            raise ValueError(f"{folder} has no {name}. Run inject_transits.py first.")
    manifest = list(csv.DictReader(open(folder / "manifest.csv")))
    pce = json.loads((folder / "pce_zones.json").read_text())
    settings = json.loads((folder / "settings.json").read_text())
    star, sector = settings["star_id"], settings["sector"]
    if pce.get("star_id") != star:
        raise ValueError(f"pce_zones.json is for {pce.get('star_id')!r}, expected {star!r}.")

    ids = {int(r["planet_id"]) for r in manifest}
    if only is not None and not only <= ids:
        raise ValueError(f"Unknown planet numbers: {sorted(only - ids)}")
    todo = [r for r in manifest if only is None or int(r["planet_id"]) in only]

    t_start = time.perf_counter()
    for i, row in enumerate(todo, start=1):
        out = tls_result_path(folder, star, row["file"])
        if out.exists():
            continue
        print(f"\n=== TLS on planet {row['planet_id']} ({row['kind']}), {i} of {len(todo)} ===",
              flush=True)
        cmd = [str(c) for c in (py_tls, EXP / "run_tls_standalone.py", star, "--lightcurve",
                                folder / row["file"], "--output-dir", out.parent)]
        if runner(cmd) != 0 or not out.exists():
            raise RuntimeError(f"TLS failed on planet {row['planet_id']}. Finished results are "
                               "kept; run the same command again to carry on.")

    scores = []
    for row in todo:
        out = tls_result_path(folder, star, row["file"])
        if out.exists():
            tls = json.loads(out.read_text())
            if tls.get("star_id") != star:
                raise ValueError(f"{out} is for {tls.get('star_id')!r}, expected {star!r}.")
            scores.append(score_planet(row, tls, pce, tol))
    if not scores:
        raise ValueError("No TLS results to score.")

    summ = summarize(scores, len(manifest))
    summ["star_id"], summ["sector"] = star, sector
    summ["seconds_this_run"] = round(time.perf_counter() - t_start, 1)
    report = folder / REPORT_NAME
    full = dict(settings=settings, pce=pce, manifest=manifest)

    if not summ["complete"] or keep_files:
        # Partial run (carry on later) or --keep-files: keep every file.
        write_scores(folder / "scores.csv", scores)
        (folder / "summary.json").write_text(json.dumps(summ, indent=2))
        note = None if not summ["complete"] else "All files were kept (--keep-files)."
        report.write_text(render_markdown(star, sector, summ, scores, files_note=note, **full))
        summ["cleaned_up"] = False
        return summ

    note = (f"After scoring, the {len(manifest)} injected light curves ({INJECTED_GLOB}), the "
            f"per-planet TLS outputs ({CLEANUP_DIRS[0]}/), " + ", ".join(CLEANUP_FILES)
            + " were deleted. Everything in them is in this report. To keep them, run "
            "score_injections.py with --keep-files.")
    report.write_text(render_markdown(star, sector, summ, scores, files_note=note, **full))
    if not report.exists() or report.stat().st_size == 0:
        raise RuntimeError(f"Could not write {report}; nothing was deleted.")
    removed, problems = clean_up(folder)
    if problems:
        with open(report, "a") as f:
            f.write("\nCould not delete: " + "; ".join(problems) + "\n")
        print("WARNING: could not delete: " + "; ".join(problems), file=sys.stderr)
    summ["cleaned_up"] = True
    summ["light_curves_deleted"] = removed
    return summ


def parse_args(argv=None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Score the injection test for one star.")
    p.add_argument("folder", type=Path, help="e.g. data/injections/TIC_4328_sector38")
    p.add_argument("--only", default=None,
                   help="Comma-separated planet numbers to run, e.g. 10,40,60 (gives a PARTIAL result)")
    p.add_argument("--python-tls", type=Path, default=DEFAULT_PY_TLS)
    p.add_argument("--keep-files", action="store_true",
                   help="Do not delete the injected light curves and intermediate files "
                        "after a complete run")
    return p.parse_args(argv)


def main(argv=None) -> int:
    a = parse_args(argv)
    try:
        summ = run(a.folder, parse_only(a.only), a.python_tls, keep_files=a.keep_files)
    except (ValueError, RuntimeError) as exc:
        print(f"\nERROR: {exc}", file=sys.stderr)
        return 1
    ph, un = summ["physical"], summ["unphysical"]
    print("\n" + "=" * 60)
    print(f"{summ['star_id']} sector {summ['sector']}: {summ['n_scored']} of {summ['n_planets_total']} planets scored")
    print(f"Physical   : TLS found {ph['found_by_tls']}, PCE kept {ph['pce_inside_injected']}"
          f" ({_pct(summ['physical_kept_fraction'])}) -> {summ['rule_physical']}")
    print(f"Unphysical : TLS found {un['found_by_tls']}, PCE rejected {un['pce_miss_injected']}"
          f" ({_pct(summ['unphysical_rejected_fraction'])}) -> {summ['rule_unphysical']}")
    if summ["cleaned_up"]:
        print(f"Deleted {summ['light_curves_deleted']} injected light curves and all "
              f"intermediate files. Kept only: {a.folder / REPORT_NAME}")
    else:
        print(f"Report: {a.folder / REPORT_NAME}")
    print("=" * 60)
    return 0


if __name__ == "__main__":
    sys.exit(main())
