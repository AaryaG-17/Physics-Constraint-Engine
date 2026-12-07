"""
run_star.py — Run the whole PCE-vs-TLS test on one star, from its ID alone.

    .venv/bin/python experiments/run_star.py TIC_36734222 [--sector 9]

Steps (each runs in the venv that has what it needs):
  1. fetch_lightcurve.py  (.venv-tls)  download one sector, flatten it
  2. run_tls_standalone   (.venv-tls)  TLS on the flattened light curve
  3. run_pce_standalone   (.venv)      PCE, using the data length TLS saw
  4. compare_pce_tls      (.venv)      containment + tightness
  5. make_report                       one Markdown report for the run

What is kept (everything else is deleted when the run ends):
  data/star_runs/<star_id>/report_sector<NN>.md   the report
  data/runs_log.csv                               one row per run, including failures

The downloaded light curve, lightkurve's own copy of it, and the intermediate
PCE/TLS/comparison files live in a temporary working folder that is removed at
the end, whether the run succeeded or failed. Re-running the same star and
sector replaces that report; the CSV keeps every run.

A failing step stops the run (hard error) and is logged. If TLS finds no
significant signal the comparison is marked "inconclusive": PCE cannot be
tested against noise.
"""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments"
DEFAULT_OUT_ROOT = ROOT / "data" / "star_runs"
DEFAULT_LOG_CSV = ROOT / "data" / "runs_log.csv"
DEFAULT_PY_PCE = ROOT / ".venv" / "bin" / "python"
DEFAULT_PY_TLS = ROOT / ".venv-tls" / "bin" / "python"

CSV_COLUMNS = [
    "run_started_utc", "star_id", "sector", "status", "verdict", "verdict_reason",
    "data_days", "n_points", "tls_period_days", "tls_duration_hours", "tls_depth",
    "tls_sde", "tls_fap", "tls_snr", "odd_even_sigma",
    "period_zone", "duration_zone", "depth_zone",
    "tls_trial_periods", "zone1_period_fraction",
    "tls_seconds", "pce_seconds", "total_seconds", "commit", "report",
]

VERDICT_TEXT = {
    "core": "PCE was right: TLS's signal is inside PCE's narrow zone on all three measures.",
    "pass": "PCE was right: TLS's signal is inside PCE's wide zone on all three measures.",
    "fail": "PCE missed: TLS's signal is outside PCE's zones on at least one measure. "
            "See the report for possible reasons.",
    "inconclusive": "TLS found no reliable signal, so PCE could not be tested on this star.",
}


def normalise_star_id(star_id) -> str:
    s = str(star_id).strip().upper().replace("TIC", "").strip(" _-")
    if not s.isdigit():
        raise ValueError(f"Not a TIC ID: {star_id!r}. Use e.g. TIC_25155310 or 25155310.")
    return f"TIC_{s}"


def _git_commit() -> str:
    try:
        out = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "--short", "HEAD"],
                             capture_output=True, text=True, check=True)
        return out.stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return ""


def default_runner(cmd: list[str]) -> int:
    return subprocess.run(cmd).returncode


class StepFailed(RuntimeError):
    pass


# ---------------------------------------------------------------------------
# CSV log
# ---------------------------------------------------------------------------

def _num(x) -> str:
    try:
        return f"{float(x):.6g}"
    except (TypeError, ValueError):
        return "" if x is None else str(x)


def append_log_row(csv_path: Path, row: dict) -> None:
    """Append one row to the runs log, creating it with a header if needed.

    A file whose header differs from CSV_COLUMNS is a hard error: appending
    would silently misalign the columns.
    """
    csv_path = Path(csv_path)
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    exists = csv_path.exists() and csv_path.stat().st_size > 0
    if exists:
        with open(csv_path, newline="") as f:
            header = next(csv.reader(f), [])
        if header != CSV_COLUMNS:
            raise ValueError(
                f"{csv_path} has different columns than this version writes. "
                "Move or rename it so a new log can start."
            )
    with open(csv_path, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLUMNS)
        if not exists:
            w.writeheader()
        w.writerow({k: row.get(k, "") for k in CSV_COLUMNS})


def _step_seconds(run: dict, name: str):
    for st in run["steps"]:
        if st["name"] == name:
            return st["seconds"]
    return None


def build_log_row(run: dict, fetch: dict | None = None, tls: dict | None = None,
                  pce: dict | None = None, cmp_: dict | None = None) -> dict:
    row = {
        "run_started_utc": run["started_at"], "star_id": run["star_id"],
        "sector": (fetch or {}).get("sector", run.get("requested_sector") or ""),
        "status": run["status"], "total_seconds": _num(run.get("total_seconds")),
        "commit": run.get("commit", ""), "report": run.get("report", ""),
    }
    if fetch:
        row.update(data_days=_num(fetch.get("baseline_days")), n_points=fetch.get("n_points_flat", ""))
    if tls:
        bf, cost = tls["best_fit"], tls.get("cost", {})
        row.update(tls_period_days=_num(bf["period"]), tls_duration_hours=_num(bf["duration_days"] * 24),
                   tls_depth=_num(1 - bf["depth"]), tls_sde=_num(bf["SDE"]), tls_fap=_num(bf["FAP"]),
                   tls_snr=_num(bf.get("snr")), odd_even_sigma=_num(bf["odd_even_mismatch"]),
                   tls_seconds=_num(cost.get("wall_time_seconds", _step_seconds(run, "TLS"))))
    if pce:
        row["pce_seconds"] = _num(pce.get("cost", {}).get("wall_time_seconds", _step_seconds(run, "PCE")))
    if cmp_:
        c, t = cmp_["containment"], cmp_["tightness"]
        row.update(verdict=cmp_["verdict"], verdict_reason=cmp_.get("verdict_reason") or "",
                   period_zone=c["period"]["zone"], duration_zone=c["duration"]["zone"],
                   depth_zone=c["depth"]["zone"], tls_trial_periods=t["tls_trial_periods"],
                   zone1_period_fraction=_num(t["zone1_fraction_of_trial_periods_inside"]))
    return row


# ---------------------------------------------------------------------------
# Pipeline
# ---------------------------------------------------------------------------

def run_pipeline(star_id: str, sector: int | None = None, window_days: float = 1.0,
                 py_pce: Path = DEFAULT_PY_PCE, py_tls: Path = DEFAULT_PY_TLS,
                 out_root: Path = DEFAULT_OUT_ROOT, log_csv: Path = DEFAULT_LOG_CSV,
                 runner=default_runner) -> dict:
    star = normalise_star_id(star_id)
    out_root = Path(out_root)
    out_root.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=".work_", dir=out_root))

    run = {"star_id": star, "started_at": datetime.now(timezone.utc).isoformat(),
           "status": "running", "steps": [], "requested_sector": sector,
           "commit": _git_commit()}
    parts: dict = {}
    t_start = time.perf_counter()
    current = "setup"

    def step(name: str, cmd: list[str]) -> None:
        nonlocal current
        current = name
        cmd = [str(c) for c in cmd]
        print(f"\n=== {name} ===", flush=True)
        t0 = time.perf_counter()
        rc = runner(cmd)
        run["steps"].append({"name": name, "command": cmd, "returncode": rc,
                             "seconds": round(time.perf_counter() - t0, 2)})
        if rc != 0:
            raise StepFailed(f"Step '{name}' failed (exit code {rc}).")

    try:
        # 1. download + flatten (everything it downloads goes into the working folder)
        fetch_json = work / "fetch_result.json"
        cmd = [py_tls, EXP / "fetch_lightcurve.py", star, "--flatten-window-days", window_days,
               "--result-json", fetch_json, "--out-dir", work / "lightcurves",
               "--download-dir", work / "mast"]
        if sector is not None:
            cmd += ["--sector", sector]
        step("download and flatten", cmd)
        parts["fetch"] = json.loads(fetch_json.read_text())

        # 2. TLS
        step("TLS", [py_tls, EXP / "run_tls_standalone.py", star,
                     "--lightcurve", parts["fetch"]["flat_path"], "--output-dir", work / "tls"])
        tls_path = work / "tls" / f"{star}.json"
        parts["tls"] = json.loads(tls_path.read_text())
        baseline = float(parts["tls"]["run_params"]["observation_baseline_days"])

        # 3. PCE with the data length TLS actually saw
        step("PCE", [py_pce, EXP / "run_pce_standalone.py", star,
                     "--baseline", baseline, "--output-dir", work / "pce"])
        pce_path = work / "pce" / f"{star}.json"
        parts["pce"] = json.loads(pce_path.read_text())

        # 4. compare
        step("compare", [py_pce, EXP / "compare_pce_tls.py", pce_path, tls_path,
                         "--output-dir", work / "compare"])
        parts["cmp"] = json.loads((work / "compare" / f"{star}.json").read_text())

        # 5. report (finish the timing first so the report shows it)
        current = "report"
        run["finished_at"] = datetime.now(timezone.utc).isoformat()
        from make_report import build_report
        text = build_report(work, run)
        star_dir = out_root / star
        star_dir.mkdir(parents=True, exist_ok=True)
        report_path = star_dir / f"report_sector{int(parts['fetch']['sector']):02d}.md"
        report_path.write_text(text)

        run.update(status="complete", verdict=parts["cmp"]["verdict"],
                   sector=parts["fetch"]["sector"],
                   sectors_available=parts["fetch"]["sectors_available"],
                   baseline_days=baseline, report=str(report_path),
                   total_seconds=round(time.perf_counter() - t_start, 2))
        append_log_row(log_csv, build_log_row(run, parts["fetch"], parts["tls"],
                                              parts["pce"], parts["cmp"]))
        return run

    except Exception as exc:
        if run["status"] == "running":
            run["status"] = f"failed at: {current}"
        run["error"] = str(exc)
        run["total_seconds"] = round(time.perf_counter() - t_start, 2)
        append_log_row(log_csv, build_log_row(run, parts.get("fetch"), parts.get("tls"),
                                              parts.get("pce"), parts.get("cmp")))
        raise
    finally:
        shutil.rmtree(work, ignore_errors=True)


def summary(run: dict, log_csv: Path = DEFAULT_LOG_CSV) -> str:
    return "\n".join([
        "", "=" * 60,
        f"{run['star_id']}  (sector {run['sector']} of {run['sectors_available']}, "
        f"{run['baseline_days']:.1f} days of data)",
        f"Verdict: {run['verdict'].upper()}",
        VERDICT_TEXT[run["verdict"]],
        f"Report : {run['report']}",
        f"Log    : {log_csv}",
        "=" * 60,
    ])


def parse_args(argv=None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Run the full PCE-vs-TLS test on one star.")
    p.add_argument("star_id", help='TIC ID, e.g. "TIC_36734222" or "36734222"')
    p.add_argument("--sector", type=int, default=None,
                   help="TESS sector number (default: lowest available)")
    p.add_argument("--flatten-window-days", type=float, default=1.0)
    p.add_argument("--python-pce", type=Path, default=DEFAULT_PY_PCE)
    p.add_argument("--python-tls", type=Path, default=DEFAULT_PY_TLS)
    p.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    p.add_argument("--log-csv", type=Path, default=DEFAULT_LOG_CSV)
    return p.parse_args(argv)


def main(argv=None) -> int:
    a = parse_args(argv)
    try:
        normalise_star_id(a.star_id)
    except ValueError as exc:
        print(f"\nERROR: {exc}", file=sys.stderr)
        return 1
    try:
        run = run_pipeline(a.star_id, a.sector, a.flatten_window_days,
                           a.python_pce, a.python_tls, a.out_root, a.log_csv)
    except StepFailed as exc:
        print(f"\nERROR: {exc} The failed run was added to {a.log_csv}.", file=sys.stderr)
        return 1
    except ValueError as exc:
        print(f"\nERROR: {exc}", file=sys.stderr)
        return 1
    print(summary(run, a.log_csv))
    return 0


if __name__ == "__main__":
    sys.exit(main())
