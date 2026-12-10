"""Tests for experiments/score_injections.py (synthetic folders; no TLS is run)."""

from __future__ import annotations

import csv
import importlib.util
import json
from pathlib import Path

import pytest

_SPEC = importlib.util.spec_from_file_location(
    "score_injections",
    Path(__file__).resolve().parents[2] / "experiments" / "score_injections.py",
)
si = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(si)

STAR = "TIC_4328"


def _zone(pmin, pmax, dmin, dmax, depmin, depmax, env_lo, env_hi):
    return {
        "period_min": pmin, "period_max": pmax,
        "duration_min": dmin, "duration_max": dmax,
        "depth_min": depmin, "depth_max": depmax,
        "period_duration_envelope": {
            "periods": [0.5, 3.0, 13.0],
            "duration_min": [0.3, env_lo, 1.0],
            "duration_max": [1.5, env_hi, 5.3],
        },
    }


def make_pce(star=STAR):
    return {
        "star_id": star,
        "run_params": {"observation_baseline_days": 26.4, "min_transits": 2},
        "zone_map": {
            "zone1": _zone(0.17, 13.2, 0.29, 5.29, 2e-4, 0.0304, 0.9, 3.9),
            "zone2": _zone(0.16, 13.2, 0.27, 5.64, 2e-4, 0.0336, 0.85, 4.2),
        },
    }


def _row(i, group, kind, period, dur_h, depth):
    return {"planet_id": i, "group": group, "kind": kind, "period_days": period,
            "duration_hours": dur_h, "depth_injected": depth, "file": f"inj_{i:04d}.fits"}


# Physical: inside zone 1. Deep: depth far above zone 2. Long: duration far above zone 2.
def good_physical(i, period=3.0):
    return _row(i, "physical", "physical", period, 2.5, 0.004)


def bad_deep(i, period=3.0):
    return _row(i, "unphysical", "deep", period, 2.5, 0.2)


def bad_long(i, period=3.0):
    return _row(i, "unphysical", "long", period, 9.0, 0.004)


def tls_for(period, dur_h=2.5, depth=0.004, sde=15.0):
    return {"star_id": STAR,
            "best_fit": {"period": period, "duration_days": dur_h / 24.0,
                         "depth": 1 - depth, "SDE": sde, "snr": 10.0, "FAP": 1e-4,
                         "odd_even_mismatch": 0.5},
            "cost": {"wall_time_seconds": 60.0}}


class TestMatchType:
    @pytest.mark.parametrize("p_tls, expected", [
        (3.0, "match"), (3.029, "match"), (3.031, "other"), (2.971, "match"), (2.969, "other"),
        (6.0, "double"), (6.05, "double"), (6.2, "other"),
        (1.5, "half"), (1.51, "half"), (1.6, "other"),
        (float("nan"), "other"), (-1.0, "other"), (0.0, "other")])
    def test_cases(self, p_tls, expected):
        assert si.match_type(p_tls, 3.0) == expected

    def test_tolerance_is_adjustable(self):
        assert si.match_type(3.05, 3.0, tol=0.02) == "match"


class TestZoneCheck:
    def test_inside_zone1(self):
        assert si.zone_check(make_pce(), 3.0, 2.5, 0.004) == ("zone1", [])

    def test_zone2_only(self):
        # envelope at 3.0 d: zone1 max 3.9 h, zone2 max 4.2 h
        overall, missed = si.zone_check(make_pce(), 3.0, 4.0, 0.004)
        assert overall == "zone2" and missed == []

    def test_deep_dip_is_a_miss_on_depth(self):
        assert si.zone_check(make_pce(), 3.0, 2.5, 0.2) == ("miss", ["depth"])

    def test_long_dip_is_a_miss_on_duration(self):
        assert si.zone_check(make_pce(), 3.0, 9.0, 0.004) == ("miss", ["duration"])

    def test_short_period_is_a_miss_on_period(self):
        overall, missed = si.zone_check(make_pce(), 0.1, 1.0, 0.004)
        assert overall == "miss" and "period" in missed

    def test_all_three_misses_are_listed(self):
        overall, missed = si.zone_check(make_pce(), 0.05, 20.0, 0.5)
        assert overall == "miss" and set(missed) == {"period", "duration", "depth"}


class TestScorePlanet:
    def test_found_and_kept(self):
        s = si.score_planet(good_physical(1), tls_for(3.01), make_pce())
        assert s["match"] == "match" and s["pce_zone_injected"] == "zone1"
        assert s["tls_duration_hours"] == pytest.approx(2.5)
        assert s["tls_depth"] == pytest.approx(0.004)
        assert s["tls_seconds"] == 60.0

    def test_unphysical_is_a_miss_with_reason(self):
        s = si.score_planet(bad_deep(51), tls_for(3.01, depth=0.2), make_pce())
        assert s["match"] == "match"
        assert s["pce_zone_injected"] == "miss" and s["pce_missed_injected"] == "depth"
        assert s["pce_zone_tls_values"] == "miss"

    def test_injected_and_tls_values_can_disagree(self):
        # TLS reports a shallow dip for a deep injected planet: the real pipeline would keep it.
        s = si.score_planet(bad_deep(51), tls_for(3.01, depth=0.004), make_pce())
        assert s["pce_zone_injected"] == "miss" and s["pce_zone_tls_values"] == "zone1"

    def test_wrong_period_is_not_a_match(self):
        s = si.score_planet(good_physical(1), tls_for(7.7), make_pce())
        assert s["match"] == "other"

    def test_alias_is_flagged(self):
        assert si.score_planet(good_physical(1), tls_for(6.0), make_pce())["match"] == "double"
        assert si.score_planet(good_physical(1), tls_for(1.5), make_pce())["match"] == "half"

    def test_non_number_from_tls_does_not_crash(self):
        t = tls_for(float("nan"))
        s = si.score_planet(good_physical(1), t, make_pce())
        assert s["match"] == "other" and s["pce_zone_tls_values"] == "n/a"


def _scores(n_phys_found, n_phys_kept, n_un_found, n_un_missed, n_phys_unfound=0, n_un_unfound=0):
    """Build scored rows with chosen counts."""
    pce, out, i = make_pce(), [], 0
    for k in range(n_phys_found):
        i += 1
        # kept physical: injected inside zones; rejected physical: duration too long
        row = good_physical(i) if k < n_phys_kept else _row(i, "physical", "physical", 3.0, 9.0, 0.004)
        out.append(si.score_planet(row, tls_for(3.0), pce))
    for _ in range(n_phys_unfound):
        i += 1
        out.append(si.score_planet(good_physical(i), tls_for(7.7), pce))
    for k in range(n_un_found):
        i += 1
        row = bad_deep(i) if k < n_un_missed else _row(i, "unphysical", "deep", 3.0, 2.5, 0.004)
        out.append(si.score_planet(row, tls_for(3.0), pce))
    for _ in range(n_un_unfound):
        i += 1
        out.append(si.score_planet(bad_deep(i), tls_for(7.7), pce))
    return out


class TestSummarize:
    def test_all_good_passes(self):
        s = si.summarize(_scores(20, 20, 10, 10), n_total=30)
        assert s["rule_physical"] == "PASS" and s["rule_unphysical"] == "PASS"
        assert s["physical_kept_fraction"] == 1.0

    def test_exactly_95_percent_passes(self):
        s = si.summarize(_scores(20, 19, 5, 5), n_total=25)
        assert s["rule_physical"] == "PASS"

    def test_just_below_95_percent_fails(self):
        s = si.summarize(_scores(20, 18, 5, 5), n_total=25)
        assert s["physical_kept_fraction"] == pytest.approx(0.9)
        assert s["rule_physical"] == "FAIL"

    def test_one_unphysical_kept_fails(self):
        s = si.summarize(_scores(20, 20, 10, 9), n_total=30)
        assert s["rule_unphysical"] == "FAIL" and s["unphysical"]["pce_inside_injected"] == 1

    def test_planets_tls_missed_count_for_nothing(self):
        s = si.summarize(_scores(20, 20, 10, 10, n_phys_unfound=30, n_un_unfound=30), n_total=90)
        assert s["rule_physical"] == "PASS" and s["rule_unphysical"] == "PASS"
        assert s["physical"]["not_found"] == 30 and s["unphysical"]["not_found"] == 30
        assert s["physical"]["found_by_tls"] == 20

    def test_nothing_found_is_not_testable_not_pass(self):
        s = si.summarize(_scores(0, 0, 0, 0, n_phys_unfound=5, n_un_unfound=5), n_total=10)
        assert s["rule_physical"].startswith("NOT TESTABLE")
        assert s["rule_unphysical"].startswith("NOT TESTABLE")
        assert s["physical_kept_fraction"] is None

    def test_partial_run_declares_no_result(self):
        s = si.summarize(_scores(5, 5, 5, 5), n_total=100)
        assert not s["complete"]
        assert s["rule_physical"].startswith("PARTIAL") and s["rule_unphysical"].startswith("PARTIAL")

    def test_aliases_are_counted_but_not_found(self):
        pce = make_pce()
        rows = [si.score_planet(good_physical(1), tls_for(6.0), pce),
                si.score_planet(good_physical(2), tls_for(1.5), pce),
                si.score_planet(good_physical(3), tls_for(3.0), pce)]
        s = si.summarize(rows, n_total=3)
        assert s["physical"]["double_period"] == 1 and s["physical"]["half_period"] == 1
        assert s["physical"]["found_by_tls"] == 1

    def test_unphysical_split_by_kind(self):
        pce = make_pce()
        rows = [si.score_planet(bad_deep(1), tls_for(3.0), pce),
                si.score_planet(bad_long(2), tls_for(3.0), pce)]
        s = si.summarize(rows, n_total=2)
        assert s["unphysical_by_kind"]["deep"] == {"found": 1, "pce_miss_injected": 1}
        assert s["unphysical_by_kind"]["long"] == {"found": 1, "pce_miss_injected": 1}

    def test_tls_value_counts_reported_separately(self):
        pce = make_pce()
        rows = [si.score_planet(bad_deep(1), tls_for(3.0, depth=0.004), pce)]
        s = si.summarize(rows, n_total=1)
        assert s["unphysical"]["pce_miss_injected"] == 1
        assert s["unphysical"]["pce_inside_tls_values"] == 1


class TestMarkdown:
    def test_names_failures_and_assumptions(self):
        scores = _scores(20, 18, 5, 4)
        summ = si.summarize(scores, n_total=25)
        md = si.render_markdown(STAR, 38, summ, scores)
        assert "FAIL" in md and "assumption" in md.lower()
        assert "Physical planets TLS found but PCE rejected" in md
        assert "Unphysical planets TLS found but PCE kept" in md
        assert "duration" in md      # which measure was outside the zones

    def test_partial_is_labelled(self):
        scores = _scores(2, 2, 2, 2)
        md = si.render_markdown(STAR, 38, si.summarize(scores, 100), scores)
        assert "PARTIAL" in md

    def test_no_commit_ids_or_versions(self):
        scores = _scores(2, 2, 2, 2)
        md = si.render_markdown(STAR, 38, si.summarize(scores, 4), scores).lower()
        assert "commit" not in md


class TestParseOnly:
    def test_list(self):
        assert si.parse_only("1, 5,7") == {1, 5, 7}

    def test_none(self):
        assert si.parse_only(None) is None and si.parse_only("") is None

    def test_junk_is_error(self):
        with pytest.raises(ValueError, match="comma-separated"):
            si.parse_only("1,two")


def make_folder(tmp_path, rows, star=STAR, pce=None):
    folder = tmp_path / "TIC_4328_sector38"
    folder.mkdir()
    cols = ["planet_id", "group", "kind", "period_days", "duration_hours",
            "depth_injected", "file"]
    with open(folder / "manifest.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    (folder / "pce_zones.json").write_text(json.dumps(pce or make_pce(star)))
    (folder / "settings.json").write_text(json.dumps({"star_id": star, "sector": 38}))
    return folder


def stub_runner(rows, fail_on=None, calls=None, found=True):
    by_stem = {Path(r["file"]).stem: r for r in rows}

    def runner(cmd):
        if calls is not None:
            calls.append(cmd)
        lc = Path(cmd[cmd.index("--lightcurve") + 1])
        out = Path(cmd[cmd.index("--output-dir") + 1])
        row = by_stem[lc.stem]
        if fail_on is not None and int(row["planet_id"]) == fail_on:
            return 1
        period = float(row["period_days"]) * (1.002 if found else 2.6)
        out.mkdir(parents=True, exist_ok=True)
        (out / f"{cmd[2]}.json").write_text(json.dumps(
            tls_for(period, float(row["duration_hours"]), float(row["depth_injected"]))))
        return 0
    return runner


class TestRun:
    def rows(self):
        return ([good_physical(i, 2.0 + i) for i in range(1, 5)]
                + [bad_deep(5), bad_long(6)])

    def test_full_run_writes_reports(self, tmp_path):
        rows = self.rows()
        folder = make_folder(tmp_path, rows)
        summ = si.run(folder, runner=stub_runner(rows), py_tls=Path("py"))
        assert summ["complete"] and summ["rule_physical"] == "PASS"
        assert summ["rule_unphysical"] == "PASS"
        for name in ("scores.csv", "summary.json", "summary.md"):
            assert (folder / name).exists()
        got = list(csv.DictReader(open(folder / "scores.csv")))
        assert list(got[0].keys()) == si.SCORE_COLUMNS and len(got) == 6

    def test_calls_the_existing_tls_runner_per_planet(self, tmp_path):
        rows = self.rows()
        folder = make_folder(tmp_path, rows)
        calls = []
        si.run(folder, runner=stub_runner(rows, calls=calls), py_tls=Path("py"))
        assert len(calls) == 6
        assert Path(calls[0][1]).name == "run_tls_standalone.py" and calls[0][2] == STAR
        assert str(folder / "inj_0001.fits") in calls[0]

    def test_second_run_reuses_saved_tls_results(self, tmp_path):
        rows = self.rows()
        folder = make_folder(tmp_path, rows)
        si.run(folder, runner=stub_runner(rows), py_tls=Path("py"))
        calls = []
        si.run(folder, runner=stub_runner(rows, calls=calls), py_tls=Path("py"))
        assert calls == []

    def test_only_gives_partial_result(self, tmp_path):
        rows = self.rows()
        folder = make_folder(tmp_path, rows)
        calls = []
        summ = si.run(folder, only={1, 5}, runner=stub_runner(rows, calls=calls), py_tls=Path("py"))
        assert len(calls) == 2 and summ["n_scored"] == 2 and not summ["complete"]
        assert summ["rule_physical"].startswith("PARTIAL")

    def test_failed_tls_stops_and_keeps_finished_results(self, tmp_path):
        rows = self.rows()
        folder = make_folder(tmp_path, rows)
        with pytest.raises(RuntimeError, match="planet 3"):
            si.run(folder, runner=stub_runner(rows, fail_on=3), py_tls=Path("py"))
        assert si.tls_result_path(folder, STAR, "inj_0001.fits").exists()
        assert si.tls_result_path(folder, STAR, "inj_0002.fits").exists()
        assert not si.tls_result_path(folder, STAR, "inj_0003.fits").exists()
        # carrying on only runs what is missing
        calls = []
        si.run(folder, runner=stub_runner(rows, calls=calls), py_tls=Path("py"))
        assert len(calls) == 4

    def test_planets_tls_misses_do_not_decide_the_rules(self, tmp_path):
        rows = self.rows()
        folder = make_folder(tmp_path, rows)
        summ = si.run(folder, runner=stub_runner(rows, found=False), py_tls=Path("py"))
        assert summ["physical"]["found_by_tls"] == 0
        assert summ["rule_physical"].startswith("NOT TESTABLE")

    def test_missing_files_are_hard_errors(self, tmp_path):
        folder = tmp_path / "empty"
        folder.mkdir()
        with pytest.raises(ValueError, match="manifest.csv"):
            si.run(folder, runner=lambda c: 0)

    def test_wrong_star_in_zones_is_error(self, tmp_path):
        rows = self.rows()
        folder = make_folder(tmp_path, rows, pce=make_pce("TIC_99"))
        with pytest.raises(ValueError, match="expected"):
            si.run(folder, runner=stub_runner(rows), py_tls=Path("py"))

    def test_unknown_planet_numbers_are_error(self, tmp_path):
        rows = self.rows()
        folder = make_folder(tmp_path, rows)
        with pytest.raises(ValueError, match="Unknown planet"):
            si.run(folder, only={99}, runner=stub_runner(rows), py_tls=Path("py"))

    def test_stale_result_from_another_star_is_error(self, tmp_path):
        rows = self.rows()
        folder = make_folder(tmp_path, rows)
        p = si.tls_result_path(folder, STAR, "inj_0001.fits")
        p.parent.mkdir(parents=True)
        bad = tls_for(3.0)
        bad["star_id"] = "TIC_99"
        p.write_text(json.dumps(bad))
        with pytest.raises(ValueError, match="expected"):
            si.run(folder, only={1}, runner=stub_runner(rows), py_tls=Path("py"))


class TestMain:
    def test_error_gives_exit_code_1(self, tmp_path, capsys):
        assert si.main([str(tmp_path)]) == 1
        assert "ERROR" in capsys.readouterr().err

    def test_bad_only_gives_exit_code_1(self, tmp_path, capsys):
        assert si.main([str(tmp_path), "--only", "x"]) == 1
