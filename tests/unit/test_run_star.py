"""Tests for experiments/run_star.py (fake runner, no subprocesses)."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

_SPEC = importlib.util.spec_from_file_location(
    "run_star", Path(__file__).resolve().parents[2] / "experiments" / "run_star.py")
rs = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(rs)


class FakeRunner:
    """Pretends to be the four steps: records commands and writes their outputs."""

    def __init__(self, tmp_path, fail_at=None, verdict="pass", baseline=23.83):
        self.tmp, self.fail_at, self.verdict, self.baseline = tmp_path, fail_at, verdict, baseline
        self.commands: list[list[str]] = []

    @staticmethod
    def _arg(cmd, flag):
        return cmd[cmd.index(flag) + 1]

    def __call__(self, cmd):
        self.commands.append(cmd)
        name = Path(cmd[1]).name
        if self.fail_at == name:
            return 3
        if name == "fetch_lightcurve.py":
            Path(self._arg(cmd, "--result-json")).write_text(json.dumps({
                "star_id": cmd[2], "sector": 9, "sectors_available": [9, 36],
                "flat_path": str(self.tmp / "flat.fits"), "raw_path": str(self.tmp / "raw.fits"),
                "baseline_days": self.baseline, "flatten": {"method": "biweight", "window_days": 1.0}}))
        elif name == "run_tls_standalone.py":
            out = Path(self._arg(cmd, "--output-dir")); out.mkdir(parents=True, exist_ok=True)
            (out / f"{cmd[2]}.json").write_text(json.dumps(
                {"run_params": {"observation_baseline_days": self.baseline}}))
        elif name == "run_pce_standalone.py":
            out = Path(self._arg(cmd, "--output-dir")); out.mkdir(parents=True, exist_ok=True)
            (out / f"{cmd[2]}.json").write_text("{}")
        elif name == "compare_pce_tls.py":
            out = Path(self._arg(cmd, "--output-dir")); out.mkdir(parents=True, exist_ok=True)
            (out / "TIC_36734222.json").write_text(json.dumps({"verdict": self.verdict}))
            (out / "TIC_36734222.md").write_text("# report")
        return 0


def go(tmp_path, runner, **kw):
    return rs.run_pipeline("36734222", out_root=tmp_path / "runs", runner=runner, **kw)


class TestIds:
    @pytest.mark.parametrize("raw", ["TIC_36734222", "36734222", "tic 36734222"])
    def test_normalise(self, raw):
        assert rs.normalise_star_id(raw) == "TIC_36734222"

    def test_bad_id_is_error(self):
        with pytest.raises(ValueError):
            rs.normalise_star_id("WASP-17")


class TestPipeline:
    def test_runs_four_steps_in_order(self, tmp_path):
        r = FakeRunner(tmp_path)
        go(tmp_path, r)
        assert [Path(c[1]).name for c in r.commands] == [
            "fetch_lightcurve.py", "run_tls_standalone.py",
            "run_pce_standalone.py", "compare_pce_tls.py"]

    def test_fetch_and_tls_use_tls_python_pce_and_compare_use_pce_python(self, tmp_path):
        r = FakeRunner(tmp_path)
        go(tmp_path, r, py_pce=Path("/p/pce"), py_tls=Path("/p/tls"))
        assert [c[0] for c in r.commands] == ["/p/tls", "/p/tls", "/p/pce", "/p/pce"]

    def test_pce_gets_the_baseline_tls_saw(self, tmp_path):
        r = FakeRunner(tmp_path, baseline=23.832883)
        go(tmp_path, r)
        pce = r.commands[2]
        assert float(pce[pce.index("--baseline") + 1]) == pytest.approx(23.832883)

    def test_tls_reads_the_flattened_file(self, tmp_path):
        r = FakeRunner(tmp_path)
        go(tmp_path, r)
        tls = r.commands[1]
        assert tls[tls.index("--lightcurve") + 1].endswith("flat.fits")

    def test_sector_passed_only_when_given(self, tmp_path):
        r = FakeRunner(tmp_path); go(tmp_path, r)
        assert "--sector" not in r.commands[0]
        r2 = FakeRunner(tmp_path); go(tmp_path, r2, sector=36)
        assert r2.commands[0][r2.commands[0].index("--sector") + 1] == "36"

    def test_each_star_gets_its_own_folder_with_log(self, tmp_path):
        go(tmp_path, FakeRunner(tmp_path))
        log = json.loads((tmp_path / "runs" / "TIC_36734222" / "run_log.json").read_text())
        assert log["status"] == "complete" and log["verdict"] == "pass"
        assert len(log["steps"]) == 4 and log["fetch"]["sector"] == 9

    def test_tls_and_pce_outputs_do_not_collide(self, tmp_path):
        r = FakeRunner(tmp_path); go(tmp_path, r)
        assert r.commands[1][r.commands[1].index("--output-dir") + 1] != \
               r.commands[2][r.commands[2].index("--output-dir") + 1]

    @pytest.mark.parametrize("fail_at,later", [
        ("fetch_lightcurve.py", ["run_tls_standalone.py"]),
        ("run_tls_standalone.py", ["run_pce_standalone.py", "compare_pce_tls.py"]),
        ("run_pce_standalone.py", ["compare_pce_tls.py"]),
    ])
    def test_failing_step_stops_the_run(self, tmp_path, fail_at, later):
        r = FakeRunner(tmp_path, fail_at=fail_at)
        with pytest.raises(rs.StepFailed):
            go(tmp_path, r)
        ran = [Path(c[1]).name for c in r.commands]
        assert ran[-1] == fail_at and not set(later) & set(ran)
        log = json.loads((tmp_path / "runs" / "TIC_36734222" / "run_log.json").read_text())
        assert log["status"].startswith("failed")

    def test_main_returns_1_on_failure(self, tmp_path, monkeypatch):
        monkeypatch.setattr(rs, "default_runner", FakeRunner(tmp_path, fail_at="run_tls_standalone.py"))
        monkeypatch.setattr(rs, "run_pipeline", lambda *a, **k: (_ for _ in ()).throw(rs.StepFailed("x")))
        assert rs.main(["36734222"]) == 1

    def test_bad_star_id_returns_1(self):
        assert rs.main(["WASP-17"]) == 1


class TestSummary:
    @pytest.mark.parametrize("verdict", ["core", "pass", "fail", "inconclusive"])
    def test_every_verdict_has_plain_text(self, tmp_path, verdict):
        log = go(tmp_path, FakeRunner(tmp_path, verdict=verdict))
        text = rs.summary(log)
        assert verdict.upper() in text and rs.VERDICT_TEXT[verdict] in text
