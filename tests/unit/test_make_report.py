"""Tests for experiments/make_report.py (synthetic run folder)."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

_SPEC = importlib.util.spec_from_file_location(
    "make_report", Path(__file__).resolve().parents[2] / "experiments" / "make_report.py")
mr = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(mr)

STAR = "TIC_25155310"


def _zone(pmin, pmax, dmin, dmax, depmin, depmax):
    return {"period_min": pmin, "period_max": pmax, "duration_min": dmin, "duration_max": dmax,
            "depth_min": depmin, "depth_max": depmax,
            "period_duration_envelope": {"periods": [1.0, 3.3, 13.9],
                                         "duration_min": [0.5, 0.9, 1.0],
                                         "duration_max": [2.0, 3.6, 5.0]}}


def _cmp(verdict="core", zone="zone1", zones=None):
    zones = zones or {}
    cont = {k: {"value": 1.0, "zone": zones.get(k, zone), "zone1_range": [0.0, 2.0],
                "zone2_range": [0.0, 3.0], "margin_decades": 0.5}
            for k in ("period", "duration", "depth")}
    return {"star_id": STAR, "verdict": verdict, "verdict_reason": None,
            "thresholds": {"sde_min": 9.0, "fap_max": 0.01, "odd_even_max_sigma": 3.0},
            "input_checks": [{"name": "same_star", "ok": True, "severity": "error"}],
            "containment": cont,
            "tightness": {"tls_trial_periods": 100, "zone1_trial_periods_inside": 100,
                          "zone1_fraction_of_trial_periods_inside": 1.0,
                          "depth_floor": {"pce": 2e-4, "tls_default": 1e-5}},
            "diagnostics": []}


def make_run(root: Path, verdict="core", zone="zone1", zones=None) -> Path:
    d = root / ".work_abc123"
    (d / "tls").mkdir(parents=True); (d / "pce").mkdir(); (d / "compare").mkdir()
    (d / "fetch_result.json").write_text(json.dumps({
        "star_id": STAR, "sector": 1, "sectors_available": [1, 2, 3], "baseline_days": 27.88,
        "n_points_flat": 18261,
        "flatten": {"method": "biweight", "window_days": 1.0, "flare_points_removed": 3,
                    "points_unusable": 0}}))
    (d / "tls" / f"{STAR}.json").write_text(json.dumps({
        "star_id": STAR, "periods": [0.8, 2.0, 13.9],
        "run_params": {"M_star": 1.01, "R_star": 1.24},
        "cost": {"wall_time_seconds": 64.7, "period_grid_size": 1742},
        "best_fit": {"period": 3.288, "period_uncertainty": 0.02, "duration_days": 0.138,
                     "depth": 0.9928, "SDE": 17.4, "snr": 118.3, "transit_count": 8,
                     "FAP": 8e-5, "odd_even_mismatch": 1.0}}))
    (d / "pce" / f"{STAR}.json").write_text(json.dumps({
        "star_id": STAR, "run_params": {}, "zone_map": {
            "zone1": _zone(0.14, 13.9, 0.3, 5.8, 2e-4, 0.028),
            "zone2": _zone(0.10, 20.0, 0.2, 8.0, 1e-4, 0.05),
            "stellar": {"mass_msun": 1.01, "mass_err_lo_msun": 0.13, "mass_err_hi_msun": 0.12,
                        "radius_rsun": 1.24, "radius_err_lo_rsun": 0.06, "radius_err_hi_rsun": 0.06,
                        "fetch_timestamp": "2026-12-05 14:10:00+00:00"},
            "catalog_source": "TIC-8", "n_samples": 10000, "seed": 42,
            "observation_baseline_days": 27.88, "min_transits": 2, "min_transit_depth": 2e-4}}))
    (d / "compare" / f"{STAR}.json").write_text(json.dumps(_cmp(verdict, zone, zones)))
    return d


RUN_INFO = {"started_at": "2026-12-07T10:00:00+00:00", "finished_at": "2026-12-07T10:03:00+00:00",
            "steps": [{"name": "TLS", "seconds": 64.7, "returncode": 0}]}


class TestReport:
    def test_star_name_comes_from_the_data_not_the_folder(self, tmp_path):
        text = mr.build_report(make_run(tmp_path))
        assert f"# Report: {STAR}" in text and ".work_abc123" not in text

    def test_has_all_sections(self, tmp_path):
        text = mr.build_report(make_run(tmp_path), RUN_INFO)
        for h in ("## At a glance", "## What this means", "## About the star and data",
                  "## About the data cleaning", "## About PCE", "## About TLS",
                  "## Comparison in detail", "## Input checks", "## Warnings and diagnostics",
                  "## Thresholds used", "## Run information"):
            assert h in text, h

    def test_old_headline_removed(self, tmp_path):
        text = mr.build_report(make_run(tmp_path))
        assert "it was tight" not in text and "prediction was right" not in text

    def test_no_commit_or_library_versions(self, tmp_path):
        text = mr.build_report(make_run(tmp_path), RUN_INFO).lower()
        for banned in ("repository commit", "astropy", "numpy", "pydantic", "lightkurve"):
            assert banned not in text, banned

    def test_explains_score_terms(self, tmp_path):
        text = mr.build_report(make_run(tmp_path))
        assert "SDE" in text and "FAP" in text and "signal detection efficiency" in text

    def test_star_facts_come_from_files(self, tmp_path):
        text = mr.build_report(make_run(tmp_path))
        assert "1.010" in text and "1.240" in text
        assert "sector 1" in text and "3 sectors" in text
        assert "TIC-8" in text and "seed 42" in text

    def test_run_info_table_and_times(self, tmp_path):
        text = mr.build_report(make_run(tmp_path), RUN_INFO)
        assert "| TLS | 64.7 | 0 |" in text and "10:03:00" in text

    def test_finished_time_shown_not_unknown(self, tmp_path):
        assert "Finished:** unknown" not in mr.build_report(make_run(tmp_path), RUN_INFO)

    def test_missing_run_info_is_tolerated(self, tmp_path):
        assert "## Run information" in mr.build_report(make_run(tmp_path))

    def test_missing_input_file_is_hard_error(self, tmp_path):
        d = make_run(tmp_path)
        (d / "compare" / f"{STAR}.json").unlink()
        with pytest.raises(FileNotFoundError):
            mr.build_report(d)

    def test_fmt_handles_small_and_large(self):
        assert mr._fmt(0.000123) == "1.230e-04"
        assert mr._fmt(1.5, 2) == "1.50"
        assert mr._fmt("n/a") == "n/a"


class TestZoneLines:
    _n = 0

    def lines(self, tmp_path, **kw):
        TestZoneLines._n += 1   # each call builds its own run folder
        return mr.build_report(make_run(tmp_path / f"run{TestZoneLines._n}", **kw))

    def test_all_three_in_zone1(self, tmp_path):
        t = self.lines(tmp_path)
        assert "Inside PCE's narrow zone (Zone 1):** all 3 measures (orbit time, dip length and dip depth)" in t
        assert "but not the narrow one:** none" in t

    def test_two_in_zone1_one_only_in_zone2(self, tmp_path):
        t = self.lines(tmp_path, verdict="pass", zones={"duration": "zone2"})
        assert "Zone 1):** these 2 measures (orbit time and dip depth)" in t
        assert "but not the narrow one:** only dip length" in t

    def test_only_one_in_zone1(self, tmp_path):
        t = self.lines(tmp_path, verdict="pass", zones={"duration": "zone2", "depth": "zone2"})
        assert "Zone 1):** only orbit time" in t
        assert "but not the narrow one:** these 2 measures (dip length and dip depth)" in t

    def test_none_in_zone1_all_in_zone2(self, tmp_path):
        t = self.lines(tmp_path, verdict="pass", zone="zone2")
        assert "Zone 1):** none" in t
        assert "but not the narrow one:** all 3 measures" in t

    def test_misses_listed_only_when_present(self, tmp_path):
        assert "Outside both zones" not in self.lines(tmp_path)
        t = self.lines(tmp_path, verdict="fail", zones={"depth": "miss"})
        assert "Outside both zones:** only dip depth" in t

    def test_note_for_fail_and_inconclusive_only(self, tmp_path):
        assert "cannot be checked" not in self.lines(tmp_path)
        assert "likely reasons" in self.lines(tmp_path, verdict="fail", zones={"depth": "miss"})
        assert "says nothing about PCE" in self.lines(tmp_path, verdict="inconclusive")

    def test_scope_helper(self):
        assert mr._scope([]) == "none"
        assert mr._scope(["a"]) == "only a"
        assert mr._scope(["a", "b"]) == "these 2 measures (a and b)"
        assert mr._scope(["a", "b", "c"]) == "all 3 measures (a, b and c)"
