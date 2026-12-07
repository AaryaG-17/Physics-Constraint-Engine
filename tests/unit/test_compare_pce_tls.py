"""Tests for experiments/compare_pce_tls.py (synthetic run files)."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

_SPEC = importlib.util.spec_from_file_location(
    "compare_pce_tls",
    Path(__file__).resolve().parents[2] / "experiments" / "compare_pce_tls.py",
)
cmp = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(cmp)

P_DET = 3.288349284945018


def _zone(pmin, pmax, dmin, dmax, depmin, depmax, env_lo, env_hi):
    return {
        "period_min": pmin, "period_max": pmax,
        "duration_min": dmin, "duration_max": dmax,
        "depth_min": depmin, "depth_max": depmax,
        "period_duration_envelope": {
            "periods": [1.0, P_DET, 13.5],
            "duration_min": [0.5, env_lo, 1.0],
            "duration_max": [2.0, env_hi, 5.0],
        },
    }


def make_pce(**over) -> dict:
    d = {
        "star_id": "TIC_25155310",
        "run_params": {"observation_baseline_days": 27.0, "min_transits": 2},
        "zone_map": {
            "zone1": _zone(0.1398, 13.5, 0.316, 5.79, 2e-4, 0.028, 0.89, 3.62),
            "zone2": _zone(0.10, 20.0, 0.20, 8.0, 1e-4, 0.05, 0.83, 3.83),
            "stellar": {
                "mass_msun": 1.01, "mass_err_lo_msun": 0.12568, "mass_err_hi_msun": 0.12103,
                "radius_rsun": 1.24175, "radius_err_lo_rsun": 0.057708,
                "radius_err_hi_rsun": 0.0644528,
                "fetch_timestamp": "2026-12-05 14:10:00+00:00",
            },
            "generated_at": "2026-12-05 14:10:01+00:00",
        },
    }
    d.update(over)
    return d


def make_tls(**best_over) -> dict:
    best = {"period": P_DET, "duration_days": 3.65 / 24.0, "depth": 1 - 0.0028,
            "SDE": 13.5, "snr": 51.5, "FAP": 8.0e-5, "odd_even_mismatch": 1.0}
    best.update(best_over)
    return {
        "star_id": "TIC_25155310",
        "run_params": {
            "observation_baseline_days": 27.0, "n_transits_min": 2,
            "M_star": 1.01, "M_star_min": 1.01 - 0.12568, "M_star_max": 1.01 + 0.12103,
            "R_star": 1.24175, "R_star_min": 1.24175 - 0.057708,
            "R_star_max": 1.24175 + 0.0644528,
        },
        "best_fit": best,
        "periods": [0.828 + i * (13.94 - 0.828) / 99 for i in range(100)],
    }


def run(pce=None, tls=None, **kw):
    return cmp.compare(pce or make_pce(), tls or make_tls(), **kw)


# --- containment -------------------------------------------------------------

class TestContainment:
    def test_all_zone1_is_core(self):
        r = run(tls=make_tls(duration_days=2.0 / 24.0))
        assert r["containment"]["duration"]["zone"] == "zone1"
        assert r["verdict"] == "core"

    def test_duration_in_zone2_only_is_pass(self):
        # envelope at P_DET: zone1 [0.89, 3.62], zone2 [0.83, 3.83]; 3.7 h is zone2 only
        r = run(tls=make_tls(duration_days=3.7 / 24.0))
        assert r["containment"]["period"]["zone"] == "zone1"
        assert r["containment"]["duration"]["zone"] == "zone2"
        assert r["containment"]["depth"]["zone"] == "zone1"
        assert r["verdict"] == "pass"

    def test_duration_outside_zone2_is_fail(self):
        r = run(tls=make_tls(duration_days=4.5 / 24.0))
        assert r["containment"]["duration"]["zone"] == "miss"
        assert r["verdict"] == "fail"

    def test_duration_converted_from_days_to_hours(self):
        r = run(tls=make_tls(duration_days=2.0 / 24.0))
        assert r["containment"]["duration"]["value"] == pytest.approx(2.0)

    def test_duration_uses_envelope_at_detected_period(self):
        r = run(tls=make_tls(duration_days=2.0 / 24.0))
        lo, hi = r["containment"]["duration"]["zone1_range"]
        assert (lo, hi) == pytest.approx((0.89, 3.62))
        assert r["containment"]["duration"]["method"] == "envelope"

    def test_duration_scalar_fallback_outside_envelope_range(self):
        r = run(tls=make_tls(period=0.2, duration_days=1.0 / 24.0))
        assert r["containment"]["duration"]["method"] == "scalar_fallback"
        assert r["containment"]["duration"]["zone1_range"] == pytest.approx([0.316, 5.79])

    def test_depth_is_one_minus_flux_at_bottom(self):
        r = run(tls=make_tls(depth=0.9972))
        assert r["containment"]["depth"]["value"] == pytest.approx(0.0028)

    def test_depth_below_floor_is_miss(self):
        r = run(tls=make_tls(depth=1 - 1e-5))
        assert r["containment"]["depth"]["zone"] == "miss"

    def test_period_outside_zone2_is_miss(self):
        r = run(tls=make_tls(period=25.0))
        assert r["containment"]["period"]["zone"] == "miss"
        assert r["verdict"] == "fail"

    def test_margin_negative_when_outside(self):
        r = run(tls=make_tls(period=25.0))
        assert r["containment"]["period"]["margin_decades"] < 0

    def test_margin_positive_when_inside(self):
        assert run()["containment"]["period"]["margin_decades"] > 0


# --- verdict -------------------------------------------------------------------

class TestVerdict:
    def test_low_sde_is_inconclusive(self):
        r = run(tls=make_tls(SDE=5.0))
        assert r["verdict"] == "inconclusive"
        assert "SDE" in r["verdict_reason"]

    def test_high_fap_is_inconclusive(self):
        assert run(tls=make_tls(FAP=0.2))["verdict"] == "inconclusive"

    def test_inconclusive_still_reports_containment(self):
        r = run(tls=make_tls(SDE=5.0))
        assert "period" in r["containment"]

    def test_nan_fap_is_inconclusive_even_with_high_sde(self):
        r = run(tls=make_tls(SDE=15.0, FAP=float("nan")))
        assert r["verdict"] == "inconclusive"
        assert "non_finite_score" in [d["kind"] for d in r["diagnostics"]]

    def test_nan_sde_is_inconclusive(self):
        assert run(tls=make_tls(SDE=float("nan")))["verdict"] == "inconclusive"

    def test_nan_odd_even_is_flagged_not_ignored(self):
        r = run(tls=make_tls(odd_even_mismatch=float("nan")))
        assert "odd_even_not_available" in [d["kind"] for d in r["diagnostics"]]

    def test_threshold_override(self):
        assert run(tls=make_tls(SDE=5.0), sde_min=4.0)["verdict"] in ("core", "pass")


# --- input checks --------------------------------------------------------------

class TestInputChecks:
    def test_different_star_is_hard_error(self):
        tls = make_tls()
        tls["star_id"] = "TIC_999"
        with pytest.raises(ValueError, match="Different stars"):
            run(tls=tls)

    def test_star_id_format_is_normalised(self):
        tls = make_tls()
        tls["star_id"] = "25155310"
        assert run(tls=tls)["verdict"] in ("core", "pass")

    def test_stellar_mismatch_is_hard_error(self):
        tls = make_tls()
        tls["run_params"]["R_star"] = 1.13
        with pytest.raises(ValueError, match="R_star"):
            run(tls=tls)

    def test_missing_tls_field_is_hard_error(self):
        tls = make_tls()
        del tls["best_fit"]["FAP"]
        with pytest.raises(ValueError, match="best_fit.FAP"):
            run(tls=tls)

    def test_missing_pce_stellar_is_hard_error(self):
        pce = make_pce()
        del pce["zone_map"]["stellar"]
        with pytest.raises(ValueError, match="stellar"):
            run(pce=pce)

    def test_baseline_mismatch_is_warning_not_error(self):
        tls = make_tls()
        tls["run_params"]["observation_baseline_days"] = 27.88
        r = run(tls=tls)
        chk = next(c for c in r["input_checks"] if c["name"] == "same_baseline")
        assert chk["ok"] is False and chk["severity"] == "warning"
        assert any(d["kind"] == "baseline_mismatch" for d in r["diagnostics"])

    def test_matching_baseline_ok(self):
        chk = next(c for c in run()["input_checks"] if c["name"] == "same_baseline")
        assert chk["ok"] is True

    def test_min_transits_mismatch_is_warning(self):
        tls = make_tls()
        tls["run_params"]["n_transits_min"] = 3
        chk = next(c for c in run(tls=tls)["input_checks"] if c["name"] == "same_min_transits")
        assert chk["ok"] is False and chk["severity"] == "warning"


# --- tightness -------------------------------------------------------------------

class TestTightness:
    def test_fraction_of_trial_periods_inside_zone1(self):
        t = run()["tightness"]
        assert t["tls_trial_periods"] == 100
        # zone1 period range 0.1398 to 13.5 excludes the periods above 13.5
        assert t["zone1_trial_periods_inside"] < 100
        assert t["zone1_fraction_of_trial_periods_inside"] == pytest.approx(
            t["zone1_trial_periods_inside"] / 100)

    def test_zone2_contains_at_least_zone1_periods(self):
        t = run()["tightness"]
        assert t["zone2_trial_periods_inside"] >= t["zone1_trial_periods_inside"]

    def test_depth_floor_ratio(self):
        f = run()["tightness"]["depth_floor"]
        assert f["pce_over_tls"] == pytest.approx(20.0)

    def test_widths_are_positive_decades(self):
        w = run()["tightness"]["zone1_width_decades"]
        assert all(v > 0 for v in w.values())


# --- diagnostics -------------------------------------------------------------------

class TestDiagnostics:
    def kinds(self, r):
        return [d["kind"] for d in r["diagnostics"]]

    def test_no_alias_candidates_when_nothing_missed(self):
        assert "alias_candidate" not in self.kinds(run())

    def test_alias_candidates_on_miss(self):
        r = run(tls=make_tls(period=25.0))
        aliases = [d for d in r["diagnostics"] if d["kind"] == "alias_candidate"]
        assert len(aliases) == 4
        assert any("half" in d["detail"] and "zone1" in d["detail"] for d in aliases)

    def test_odd_even_flagged(self):
        assert "odd_even_mismatch" in self.kinds(run(tls=make_tls(odd_even_mismatch=5.0)))

    def test_odd_even_not_flagged_below_threshold(self):
        assert "odd_even_mismatch" not in self.kinds(run(tls=make_tls(odd_even_mismatch=1.0)))

    def test_low_sde_flagged(self):
        assert "low_sde" in self.kinds(run(tls=make_tls(SDE=5.0)))

    def test_suspect_stellar_data_flagged(self):
        pce, tls = make_pce(), make_tls()
        s = pce["zone_map"]["stellar"]
        s.update(mass_msun=1.03, radius_rsun=1.13)
        tls["run_params"].update(
            M_star=1.03, M_star_min=1.03 - s["mass_err_lo_msun"], M_star_max=1.03 + s["mass_err_hi_msun"],
            R_star=1.13, R_star_min=1.13 - s["radius_err_lo_rsun"], R_star_max=1.13 + s["radius_err_hi_rsun"])
        assert "suspect_stellar_data" in self.kinds(run(pce=pce, tls=tls))

    def test_borderline_margin_flagged(self):
        # a depth just inside the Zone 1 floor of 2e-4
        r = run(tls=make_tls(depth=1 - 2.02e-4))
        assert "borderline_margin" in self.kinds(r)


# --- output -------------------------------------------------------------------------

class TestOutput:
    def _write(self, tmp_path, pce, tls):
        p, t = tmp_path / "pce.json", tmp_path / "tls.json"
        p.write_text(json.dumps(pce))
        t.write_text(json.dumps(tls))
        return p, t

    def test_main_writes_json_and_markdown(self, tmp_path, capsys):
        p, t = self._write(tmp_path, make_pce(), make_tls())
        out = tmp_path / "out"
        assert cmp.main([str(p), str(t), "--output-dir", str(out)]) == 0
        assert (out / "TIC_25155310.json").exists()
        assert (out / "TIC_25155310.md").exists()
        assert "TIC_25155310" in capsys.readouterr().out

    def test_json_output_round_trips(self, tmp_path):
        p, t = self._write(tmp_path, make_pce(), make_tls())
        out = tmp_path / "out"
        cmp.main([str(p), str(t), "--output-dir", str(out)])
        res = json.loads((out / "TIC_25155310.json").read_text())
        assert res["verdict"] in ("core", "pass")
        assert res["containment"]["depth"]["zone"] == "zone1"

    def test_markdown_has_sections(self):
        md = cmp.render_markdown(run())
        for h in ("## Containment", "## Tightness", "## Input checks", "## Diagnostics"):
            assert h in md

    def test_console_line_contains_verdict(self):
        assert "PASS" in cmp.console_line(run(tls=make_tls(duration_days=3.7 / 24.0)))

    def test_bad_input_exits_with_error(self, tmp_path):
        tls = make_tls()
        tls["star_id"] = "TIC_1"
        p, t = self._write(tmp_path, make_pce(), tls)
        with pytest.raises(ValueError):
            cmp.main([str(p), str(t), "--output-dir", str(tmp_path / "o")])
