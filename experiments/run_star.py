"""
run_star.py — Run the whole PCE-vs-TLS test on one star, from its ID alone.

    .venv/bin/python experiments/run_star.py TIC_36734222 [--sector 9]

Steps (each runs in the venv that has what it needs):
  1. fetch_lightcurve.py  (.venv-tls)  download one sector, flatten it
  2. run_tls_standalone   (.venv-tls)  TLS on the flattened light curve
  3. run_pce_standalone   (.venv)      PCE, using the data length TLS saw
  4. compare_pce_tls      (.venv)      containment + tightness report

Everything for the star lands in data/star_runs/<star_id>/:
  fetch_result.json, tls/, pce/, compare/, run_log.json

A failing step stops the run (hard error); run_log.json records how far it
got. If TLS finds no significant signal the comparison is marked
"inconclusive": PCE cannot be tested against noise.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments"
DEFAULT_OUT_ROOT = ROOT / "data" / "star_runs"
DEFAULT_PY_PCE = ROOT / ".venv" / "bin" / "python"
DEFAULT_PY_TLS = ROOT / ".venv-tls" / "bin" / "python"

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


def default_runner(cmd: list[str]) -> int:
    return subprocess.run(cmd).returncode


class StepFailed(RuntimeError):
    pass


def run_pipeline(star_id: str, sector: int | None = None, window_days: float = 1.0,
                 py_pce: Path = DEFAULT_PY_PCE, py_tls: Path = DEFAULT_PY_TLS,
                 out_root: Path = DEFAULT_OUT_ROOT, lightcurve_dir: Path | None = None,
                 runner=default_runner) -> dict:
    star = normalise_star_id(star_id)
    star_dir = out_root / star
    tls_dir, pce_dir, cmp_dir = star_dir / "tls", star_dir / "pce", star_dir / "compare"
    star_dir.mkdir(parents=True, exist_ok=True)

    log = {"star_id": star, "started_at": datetime.now(timezone.utc).isoformat(),
           "status": "running", "steps": [], "requested_sector": sector}
    log_path = star_dir / "run_log.json"

    def step(name: str, cmd: list[str]) -> None:
        cmd = [str(c) for c in cmd]
        print(f"\n=== {name} ===", flush=True)
        t0 = time.perf_counter()
        rc = runner(cmd)
        log["steps"].append({"name": name, "command": cmd, "returncode": rc,
                             "seconds": round(time.perf_counter() - t0, 2)})
        log_path.write_text(json.dumps(log, indent=2))
        if rc != 0:
            log["status"] = f"failed at: {name}"
            log_path.write_text(json.dumps(log, indent=2))
            raise StepFailed(f"Step '{name}' failed (exit code {rc}). See {log_path}.")

    # 1. download + flatten
    fetch_json = star_dir / "fetch_result.json"
    cmd = [py_tls, EXP / "fetch_lightcurve.py", star, "--flatten-window-days", window_days,
           "--result-json", fetch_json]
    if sector is not None:
        cmd += ["--sector", sector]
    if lightcurve_dir is not None:
        cmd += ["--out-dir", lightcurve_dir]
    step("download and flatten", cmd)
    fetched = json.loads(fetch_json.read_text())
    log["fetch"] = fetched

    # 2. TLS
    step("TLS", [py_tls, EXP / "run_tls_standalone.py", star,
                 "--lightcurve", fetched["flat_path"], "--output-dir", tls_dir])
    tls_path = tls_dir / f"{star}.json"
    baseline = float(json.loads(tls_path.read_text())["run_params"]["observation_baseline_days"])
    log["baseline_days"] = baseline

    # 3. PCE with the data length TLS actually saw
    step("PCE", [py_pce, EXP / "run_pce_standalone.py", star,
                 "--baseline", baseline, "--output-dir", pce_dir])
    pce_path = pce_dir / f"{star}.json"

    # 4. compare
    step("compare", [py_pce, EXP / "compare_pce_tls.py", pce_path, tls_path,
                     "--output-dir", cmp_dir])
    result = json.loads((cmp_dir / f"{star}.json").read_text())

    log["verdict"] = result["verdict"]
    log["outputs"] = {"tls": str(tls_path), "pce": str(pce_path),
                      "report_md": str(cmp_dir / f"{star}.md"),
                      "report_json": str(cmp_dir / f"{star}.json")}
    log["status"] = "complete"
    log["finished_at"] = datetime.now(timezone.utc).isoformat()
    log_path.write_text(json.dumps(log, indent=2))
    return log


def summary(log: dict) -> str:
    f = log["fetch"]
    return "\n".join([
        "", "=" * 60,
        f"{log['star_id']}  (sector {f['sector']} of {f['sectors_available']}, "
        f"{log['baseline_days']:.1f} days of data)",
        f"Verdict: {log['verdict'].upper()}",
        VERDICT_TEXT[log["verdict"]],
        f"Report : {log['outputs']['report_md']}",
        f"Log    : {Path(log['outputs']['report_md']).parents[1] / 'run_log.json'}",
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
    return p.parse_args(argv)


def main(argv=None) -> int:
    a = parse_args(argv)
    try:
        log = run_pipeline(a.star_id, a.sector, a.flatten_window_days,
                           a.python_pce, a.python_tls, a.out_root)
    except (StepFailed, ValueError) as exc:
        print(f"\nERROR: {exc}", file=sys.stderr)
        return 1
    print(summary(log))
    return 0


if __name__ == "__main__":
    sys.exit(main())
