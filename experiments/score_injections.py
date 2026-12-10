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

Writes into the injection folder: scores.csv, summary.json, summary.md.
Runs in .venv (numpy only); TLS itself runs in .venv-tls through a subprocess.
"""

from __future__ import annotations

import argparse
import csv
import json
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

SCORE_COLUMNS = [
    "planet_id", "group", "kind", "period_injected", "duration_hours_injected",
    "depth_injected", "tls_period", "tls_duration_hours", "tls_depth", "tls_sde",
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

    def rule(frac, minimum):
        if not out["complete"]:
            return "PARTIAL (not a valid test result)"
        if frac is None:
            return "NOT TESTABLE (TLS found none of this group)"
        return "PASS" if frac >= minimum - 1e-12 else "FAIL"

    out["rule_physical"] = rule(ph_frac, physical_min)
    out["rule_unphysical"] = rule(un_frac, unphysical_min)
    out["thresholds"] = {"period_tolerance": PERIOD_TOLERANCE,
                         "physical_kept_min": physical_min,
                         "unphysical_miss_min": unphysical_min,
                         "note": "Assumptions; none has a published source."}
    return out


def _pct(x):
    return "n/a" if x is None else f"{100 * x:.1f}%"


def render_markdown(star: str, sector, summ: dict, scores: list[dict]) -> str:
    ph, un = summ["physical"], summ["unphysical"]
    th = summ["thresholds"]
    lines = [
        f"# Injection test: {star}, sector {sector}", "",
        "## At a glance",
        f"- Planets scored: {summ['n_scored']} of {summ['n_planets_total']}"
        + ("" if summ["complete"] else "  (PARTIAL: no pass or fail is declared)"),
        f"- Physical planets, rule (at least {100 * th['physical_kept_min']:.0f}% kept by PCE): "
        f"**{summ['rule_physical']}**",
        f"- Unphysical planets, rule ({100 * th['unphysical_miss_min']:.0f}% rejected by PCE): "
        f"**{summ['rule_unphysical']}**", "",
        "## What was counted",
        f"- TLS \"found\" a planet if its best period was within "
        f"{100 * th['period_tolerance']:.0f}% of the injected period.",
        "- \"Inside PCE's zones\" means period, dip length and dip depth are all inside "
        "Zone 1 or Zone 2. \"Miss\" means at least one is outside both.",
        "- This uses the injected (true) values. Planets TLS did not find count for or "
        "against nothing.", "",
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
    lines += ["", "Same check using the values TLS measured (what the real pipeline sees):",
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
    lines += ["", "## What this does not show",
              "- It covers one star. A pass here says PCE behaved on this star, not in general.",
              "- Every threshold above is an assumption without a published source.",
              "- The fake planets use circular orbits and one fixed limb-darkening value, so "
              "real planets with other shapes are not covered.", ""]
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


def run(folder: Path, only: set[int] | None = None, py_tls: Path = DEFAULT_PY_TLS,
        tol: float = PERIOD_TOLERANCE, runner=default_runner) -> dict:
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
    write_scores(folder / "scores.csv", scores)
    (folder / "summary.json").write_text(json.dumps(summ, indent=2))
    (folder / "summary.md").write_text(render_markdown(star, sector, summ, scores))
    return summ


def parse_args(argv=None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Score the injection test for one star.")
    p.add_argument("folder", type=Path, help="e.g. data/injections/TIC_4328_sector38")
    p.add_argument("--only", default=None,
                   help="Comma-separated planet numbers to run, e.g. 10,40,60 (gives a PARTIAL result)")
    p.add_argument("--python-tls", type=Path, default=DEFAULT_PY_TLS)
    return p.parse_args(argv)


def main(argv=None) -> int:
    a = parse_args(argv)
    try:
        summ = run(a.folder, parse_only(a.only), a.python_tls)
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
    print(f"Report: {a.folder / 'summary.md'}")
    print("=" * 60)
    return 0


if __name__ == "__main__":
    sys.exit(main())
