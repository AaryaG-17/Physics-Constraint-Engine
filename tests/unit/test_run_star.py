"""Tests for experiments/run_star.py (fake runner, no subprocesses)."""

from __future__ import annotations

import csv
import importlib.util
import json
import sys
from pathlib import Path

import pytest

_SPEC = importlib.util.spec_from_file_location(
    "run_star", Path(__file__).resolve().parents[2] / "experiments" / "run_star.py")
rs = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(rs)

STAR = "TIC_36734222"


def _tls_json(baseline):
    return {"run_params": {"observation_baseline_days": baseline},
            "cost": {"wall_time_seconds": 64.7},
            "best_fit": {"period": 0.8137, "duration_days": 1.37 / 24, "depth": 0.98255,
                         "SDE": 25.9, "FAP": 8e-5, "snr": 295.5, "odd_even_mismatch": 1.1}}


def _cmp_json(verdict):
    z = {"zone": "zone1", "value": 1.0}
    return {"verdict": verdict, "verdict_reason": None,
            "containment": {"period": z, "duration": z, "depth": z},
            "tightness": {"tls_trial_periods": 2690, "zone1_fraction_of_trial_periods_inside": 1.0}}


class FakeRunner:
    """Pretends to be the steps: records commands and writes their outputs."""

    def __init__(self, fail_at=None, verdict="core", baseline=23.83):
        self.fail_at, self.verdict, self.baseline = fail_at, verdict, baseline
        self.commands: list[list[str]] = []
        self.work_dirs: list[Path] = []

    @staticmethod
    def _arg(cmd, flag):
        return cmd[cmd.index(flag) + 1]

    def __call__(self, cmd):
        self.commands.append(cmd)
        name = Path(cmd[1]).name
        if self.fail_at == name:
            return 3
        if name == "fetch_lightcurve.py":
            rj = Path(self._arg(cmd, "--result-json"))
            self.work_dirs.append(rj.parent)
            lc = Path(self._arg(cmd, "--out-dir")); lc.mkdir(parents=True, exist_ok=True)
            mast = Path(self._arg(cmd, "--download-dir")); mast.mkdir(parents=True, exist_ok=True)
            (lc / "flat.fits").write_text("x"); (mast / "raw.fits").write_text("x")
            rj.write_text(json.dumps({
                "star_id": cmd[2], "sector": 9, "sectors_available": [9, 36],
                "flat_path": str(lc / "flat.fits"), "baseline_days": self.baseline,
                "n_points_flat": 15259, "flatten": {"method": "biweight"}}))
        elif name == "run_tls_standalone.py":
            out = Path(self._arg(cmd, "--output-dir")); out.mkdir(parents=True, exist_ok=True)
            (out / f"{cmd[2]}.json").write_text(json.dumps(_tls_json(self.baseline)))
        elif name == "run_pce_standalone.py":
            out = Path(self._arg(cmd, "--output-dir")); out.mkdir(parents=True, exist_ok=True)
            (out / f"{cmd[2]}.json").write_text(json.dumps({"cost": {"wall_time_seconds": 0.4}}))
        elif name == "compare_pce_tls.py":
            out = Path(self._arg(cmd, "--output-dir")); out.mkdir(parents=True, exist_ok=True)
            (out / f"{STAR}.json").write_text(json.dumps(_cmp_json(self.verdict)))
        return 0


@pytest.fixture(autouse=True)
def _stub_report(monkeypatch):
    """The real report needs full run files; the fake runner writes stubs, so stub the report."""
    import types
    stub = types.ModuleType("make_report")
    stub.build_report = lambda work, run_info=None: "# stub report"
    monkeypatch.setitem(sys.modules, "make_report", stub)


def go(tmp_path, runner, **kw):
    return rs.run_pipeline("36734222", out_root=tmp_path / "runs",
                           log_csv=tmp_path / "runs_log.csv", runner=runner, **kw)


def rows(tmp_path):
    with open(tmp_path / "runs_log.csv", newline="") as f:
        return list(csv.DictReader(f))


class TestIds:
    @pytest.mark.parametrize("raw", ["TIC_36734222", "36734222", "tic 36734222"])
    def test_normalise(self, raw):
        assert rs.normalise_star_id(raw) == STAR

    def test_bad_id_is_error(self):
        with pytest.raises(ValueError):
            rs.normalise_star_id("WASP-17")


class TestPipeline:
    def test_runs_four_steps_in_order(self, tmp_path):
        r = FakeRunner(); go(tmp_path, r)
        assert [Path(c[1]).name for c in r.commands] == [
            "fetch_lightcurve.py", "run_tls_standalone.py",
            "run_pce_standalone.py", "compare_pce_tls.py"]

    def test_venvs_per_step(self, tmp_path):
        r = FakeRunner(); go(tmp_path, r, py_pce=Path("/p/pce"), py_tls=Path("/p/tls"))
        assert [c[0] for c in r.commands] == ["/p/tls", "/p/tls", "/p/pce", "/p/pce"]

    def test_pce_gets_the_baseline_tls_saw(self, tmp_path):
        r = FakeRunner(baseline=23.832883); go(tmp_path, r)
        pce = r.commands[2]
        assert float(pce[pce.index("--baseline") + 1]) == pytest.approx(23.832883)

    def test_tls_reads_the_flattened_file(self, tmp_path):
        r = FakeRunner(); go(tmp_path, r)
        tls = r.commands[1]
        assert tls[tls.index("--lightcurve") + 1].endswith("flat.fits")

    def test_sector_passed_only_when_given(self, tmp_path):
        r = FakeRunner(); go(tmp_path, r)
        assert "--sector" not in r.commands[0]
        r2 = FakeRunner(); go(tmp_path, r2, sector=36)
        assert r2.commands[0][r2.commands[0].index("--sector") + 1] == "36"

    def test_downloads_are_sent_to_the_working_folder(self, tmp_path):
        r = FakeRunner(); go(tmp_path, r)
        fetch = r.commands[0]
        work = r.work_dirs[0]
        assert Path(fetch[fetch.index("--out-dir") + 1]).parent == work
        assert Path(fetch[fetch.index("--download-dir") + 1]).parent == work

    def test_tls_and_pce_outputs_do_not_collide(self, tmp_path):
        r = FakeRunner(); go(tmp_path, r)
        a = r.commands[1][r.commands[1].index("--output-dir") + 1]
        b = r.commands[2][r.commands[2].index("--output-dir") + 1]
        assert a != b


class TestWhatIsKept:
    def test_only_the_report_remains(self, tmp_path):
        go(tmp_path, FakeRunner())
        files = sorted(p.relative_to(tmp_path / "runs").as_posix()
                       for p in (tmp_path / "runs").rglob("*") if p.is_file())
        assert files == [f"{STAR}/report_sector09.md"]

    def test_working_folder_is_deleted(self, tmp_path):
        r = FakeRunner(); go(tmp_path, r)
        assert not r.work_dirs[0].exists()
        assert not any(p.name.startswith(".work_") for p in (tmp_path / "runs").iterdir())

    def test_downloaded_data_is_deleted(self, tmp_path):
        go(tmp_path, FakeRunner())
        assert not list((tmp_path / "runs").rglob("*.fits"))

    def test_report_content_is_saved(self, tmp_path):
        run = go(tmp_path, FakeRunner())
        assert Path(run["report"]).read_text() == "# stub report"

    def test_rerun_same_sector_replaces_report_but_log_keeps_both(self, tmp_path):
        go(tmp_path, FakeRunner()); go(tmp_path, FakeRunner())
        assert len(list((tmp_path / "runs" / STAR).glob("*.md"))) == 1
        assert len(rows(tmp_path)) == 2

    @pytest.mark.parametrize("fail_at", ["fetch_lightcurve.py", "run_tls_standalone.py",
                                         "run_pce_standalone.py", "compare_pce_tls.py"])
    def test_working_folder_deleted_even_on_failure(self, tmp_path, fail_at):
        r = FakeRunner(fail_at=fail_at)
        with pytest.raises(rs.StepFailed):
            go(tmp_path, r)
        assert not any(p.name.startswith(".work_") for p in (tmp_path / "runs").iterdir())


class TestFailures:
    @pytest.mark.parametrize("fail_at,later", [
        ("fetch_lightcurve.py", ["run_tls_standalone.py"]),
        ("run_tls_standalone.py", ["run_pce_standalone.py", "compare_pce_tls.py"]),
        ("run_pce_standalone.py", ["compare_pce_tls.py"]),
    ])
    def test_failing_step_stops_the_run(self, tmp_path, fail_at, later):
        r = FakeRunner(fail_at=fail_at)
        with pytest.raises(rs.StepFailed):
            go(tmp_path, r)
        ran = [Path(c[1]).name for c in r.commands]
        assert ran[-1] == fail_at and not set(later) & set(ran)

    def test_failed_run_is_logged_with_the_step(self, tmp_path):
        with pytest.raises(rs.StepFailed):
            go(tmp_path, FakeRunner(fail_at="run_pce_standalone.py"))
        (row,) = rows(tmp_path)
        assert row["status"] == "failed at: PCE" and row["star_id"] == STAR
        assert row["tls_sde"] != "" and row["verdict"] == ""   # TLS finished, compare never ran

    def test_failed_run_leaves_no_report(self, tmp_path):
        with pytest.raises(rs.StepFailed):
            go(tmp_path, FakeRunner(fail_at="compare_pce_tls.py"))
        assert not list((tmp_path / "runs").rglob("*.md"))

    def test_report_error_is_logged_and_raised(self, tmp_path, monkeypatch):
        import types
        bad = types.ModuleType("make_report")
        bad.build_report = lambda *a, **k: (_ for _ in ()).throw(KeyError("zone_map"))
        monkeypatch.setitem(sys.modules, "make_report", bad)
        with pytest.raises(KeyError):
            go(tmp_path, FakeRunner())
        assert rows(tmp_path)[0]["status"] == "failed at: report"

    def test_main_returns_1_on_failed_step(self, tmp_path, monkeypatch):
        monkeypatch.setattr(rs, "default_runner", FakeRunner(fail_at="run_tls_standalone.py"))
        monkeypatch.setattr(rs, "run_pipeline",
                            lambda *a, **k: (_ for _ in ()).throw(rs.StepFailed("x")))
        assert rs.main(["36734222", "--log-csv", str(tmp_path / "l.csv")]) == 1

    def test_bad_star_id_returns_1_and_logs_nothing(self, tmp_path):
        assert rs.main(["WASP-17", "--log-csv", str(tmp_path / "l.csv"),
                        "--out-root", str(tmp_path / "r")]) == 1
        assert not (tmp_path / "l.csv").exists()


class TestCsvLog:
    def test_header_and_one_row(self, tmp_path):
        go(tmp_path, FakeRunner())
        with open(tmp_path / "runs_log.csv", newline="") as f:
            assert next(csv.reader(f)) == rs.CSV_COLUMNS
        (row,) = rows(tmp_path)
        assert row["status"] == "complete" and row["verdict"] == "core"
        assert row["sector"] == "9" and row["star_id"] == STAR

    def test_values_recorded(self, tmp_path):
        go(tmp_path, FakeRunner())
        (row,) = rows(tmp_path)
        assert float(row["tls_period_days"]) == pytest.approx(0.8137)
        assert float(row["tls_duration_hours"]) == pytest.approx(1.37)
        assert float(row["tls_depth"]) == pytest.approx(0.01745)
        assert float(row["tls_sde"]) == pytest.approx(25.9)
        assert row["period_zone"] == "zone1" and row["tls_trial_periods"] == "2690"
        assert float(row["tls_seconds"]) == pytest.approx(64.7)
        assert float(row["pce_seconds"]) == pytest.approx(0.4)

    def test_appends_without_repeating_the_header(self, tmp_path):
        go(tmp_path, FakeRunner()); go(tmp_path, FakeRunner(verdict="pass"))
        text = (tmp_path / "runs_log.csv").read_text().splitlines()
        assert len(text) == 3 and text[0].startswith("run_started_utc")
        assert [r["verdict"] for r in rows(tmp_path)] == ["core", "pass"]

    def test_different_header_is_hard_error(self, tmp_path):
        (tmp_path / "runs_log.csv").write_text("a,b,c\n1,2,3\n")
        with pytest.raises(ValueError, match="different columns"):
            go(tmp_path, FakeRunner())
        assert (tmp_path / "runs_log.csv").read_text() == "a,b,c\n1,2,3\n"

    def test_every_row_has_every_column(self, tmp_path):
        go(tmp_path, FakeRunner())
        with pytest.raises(rs.StepFailed):
            go(tmp_path, FakeRunner(fail_at="run_tls_standalone.py"))
        assert all(set(r) == set(rs.CSV_COLUMNS) for r in rows(tmp_path))


class TestSummary:
    @pytest.mark.parametrize("verdict", ["core", "pass", "fail", "inconclusive"])
    def test_every_verdict_has_plain_text(self, tmp_path, verdict):
        run = go(tmp_path, FakeRunner(verdict=verdict))
        text = rs.summary(run, tmp_path / "runs_log.csv")
        assert verdict.upper() in text and rs.VERDICT_TEXT[verdict] in text
        assert "runs_log.csv" in text
