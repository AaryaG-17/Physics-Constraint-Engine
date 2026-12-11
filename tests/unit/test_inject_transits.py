"""Tests for experiments/inject_transits.py (no network; synthetic light curves).

Tests that need batman or lightkurve (the TLS venv) are skipped elsewhere.
"""

from __future__ import annotations

import csv
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

_SPEC = importlib.util.spec_from_file_location(
    "inject_transits",
    Path(__file__).resolve().parents[2] / "experiments" / "inject_transits.py",
)
it = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(it)

CADENCE = 2 / 1440


def _time(days=26.0, gap=(12.0, 13.0)):
    t = np.arange(0, days, CADENCE)
    if gap:
        t = t[(t < gap[0]) | (t > gap[1])]
    return t + 2459000.0


def _write_log(path, rows):
    cols = ["star_id", "sector", "status", "verdict"]
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow(r)


MASS, RADIUS = 1.1, 1.19


def fake_pce(mass=MASS, radius=RADIUS, widest_scale=1.0, star="TIC_4328"):
    """A PCE result shaped like the real one. Its widest allowed dip follows TLS's own rule
    before TLS's partial-transit allowance, as the real PCE zones do (checked on TIC_1275)."""
    periods = np.geomspace(0.14, 200.0, 90)
    widest = np.array([it._tls_t14_hours(p, mass + 0.14, radius + 0.05, small=False)
                       for p in periods]) * widest_scale

    def zone(scale):
        return {"period_min": 0.14, "period_max": 13.0, "duration_min": 0.2,
                "duration_max": float(widest.max() * scale), "depth_min": 2e-4, "depth_max": 0.04,
                "period_duration_envelope": {"periods": periods.tolist(),
                                             "duration_min": (0.2 * widest / widest.max()).tolist(),
                                             "duration_max": (widest * scale).tolist()}}

    return {"star_id": star, "run_params": {"observation_baseline_days": 26.0, "min_transits": 2},
            "zone_map": {"zone1": zone(0.94), "zone2": zone(1.0),
                         "stellar": {"mass_msun": mass, "mass_err_lo_msun": 0.12,
                                     "mass_err_hi_msun": 0.14, "radius_rsun": radius,
                                     "radius_err_lo_rsun": 0.06, "radius_err_hi_rsun": 0.05}}}


def make_reach(baseline=26.0, **kw):
    return it.reach_from_pce(fake_pce(**kw), baseline)


class TestFileName:
    def test_reads_star_and_sector(self):
        p = "data/real_lightcurves/TIC_4328_sector38_spoc120s_flat.fits"
        assert it.parse_lightcurve_name(p) == ("TIC_4328", 38)

    @pytest.mark.parametrize("name", [
        "TIC_4328_sector38_spoc120s.fits",        # raw, not flat
        "TIC_4328_flat.fits", "other.fits", "TIC_x_sector1_spoc120s_flat.fits"])
    def test_other_names_are_hard_errors(self, name):
        with pytest.raises(ValueError, match="Cannot read"):
            it.parse_lightcurve_name(name)


class TestQuietCheck:
    def test_inconclusive_passes(self, tmp_path):
        log = tmp_path / "log.csv"
        _write_log(log, [dict(star_id="TIC_4328", sector="38", status="complete",
                              verdict="inconclusive")])
        it.check_quiet(log, "TIC_4328", 38)

    def test_missing_log_is_error(self, tmp_path):
        with pytest.raises(ValueError, match="not found"):
            it.check_quiet(tmp_path / "none.csv", "TIC_4328", 38)

    def test_star_never_run_is_error(self, tmp_path):
        log = tmp_path / "log.csv"
        _write_log(log, [dict(star_id="TIC_1", sector="38", status="complete",
                              verdict="inconclusive")])
        with pytest.raises(ValueError, match="No completed run"):
            it.check_quiet(log, "TIC_4328", 38)

    def test_other_sector_does_not_count(self, tmp_path):
        log = tmp_path / "log.csv"
        _write_log(log, [dict(star_id="TIC_4328", sector="11", status="complete",
                              verdict="inconclusive")])
        with pytest.raises(ValueError, match="No completed run"):
            it.check_quiet(log, "TIC_4328", 38)

    def test_failed_run_does_not_count(self, tmp_path):
        log = tmp_path / "log.csv"
        _write_log(log, [dict(star_id="TIC_4328", sector="38",
                              status="failed at: TLS", verdict="")])
        with pytest.raises(ValueError, match="No completed run"):
            it.check_quiet(log, "TIC_4328", 38)

    @pytest.mark.parametrize("verdict", ["core", "pass", "fail"])
    def test_star_with_a_signal_is_refused(self, tmp_path, verdict):
        log = tmp_path / "log.csv"
        _write_log(log, [dict(star_id="TIC_4328", sector="38", status="complete",
                              verdict=verdict)])
        with pytest.raises(ValueError, match="not a quiet star"):
            it.check_quiet(log, "TIC_4328", 38)

    def test_latest_run_wins(self, tmp_path):
        log = tmp_path / "log.csv"
        _write_log(log, [
            dict(star_id="TIC_4328", sector="38", status="complete", verdict="inconclusive"),
            dict(star_id="TIC_4328", sector="38", status="complete", verdict="core")])
        with pytest.raises(ValueError, match="not a quiet star"):
            it.check_quiet(log, "TIC_4328", 38)


class TestPhysics:
    def test_earth_orbit_size(self):
        assert it.a_over_rs(365.25, 1.0, 1.0) == pytest.approx(215.0, rel=0.01)

    def test_period_inverts_orbit_size(self):
        a = it.a_over_rs(3.7, 1.1, 1.2)
        assert it.period_for_a_over_rs(a, 1.1, 1.2) == pytest.approx(3.7, rel=1e-9)

    def test_earth_transit_length(self):
        a = it.a_over_rs(365.25, 1.0, 1.0)
        assert 12.5 < it.duration_hours(365.25, a, 0.009, 0.0) < 13.5

    def test_higher_impact_parameter_shortens_transit(self):
        a = it.a_over_rs(5.0, 1.0, 1.0)
        assert it.duration_hours(5.0, a, 0.05, 0.8) < it.duration_hours(5.0, a, 0.05, 0.0)

    def test_no_transit_is_error(self):
        with pytest.raises(ValueError, match="No transit"):
            it.duration_hours(5.0, 1.05, 0.1, 0.0)  # orbit inside star + planet


class TestTransitCount:
    def test_counts_transits_with_data(self):
        t = _time(days=25.5, gap=None)     # transits at days 1, 6, 11, 16, 21
        assert it.count_observed_transits(t, t[0] + 1.0, 5.0, 0.1, CADENCE) == 5

    def test_transit_in_a_gap_is_not_counted(self):
        t = _time(days=26.0, gap=(12.0, 13.0))
        n_all = it.count_observed_transits(_time(gap=None), t[0] + 2.5, 5.0, 0.1, CADENCE)
        n_gap = it.count_observed_transits(t, t[0] + 2.5, 5.0, 0.1, CADENCE)
        assert n_gap == n_all - 1      # the transit at day 12.5 falls in the gap


class TestDrawPlanets:
    def setup_method(self):
        self.t = _time()
        self.reach = make_reach(float(self.t[-1] - self.t[0]))
        self.planets = it.draw_planets(self.t, 1.1, 1.19, 20, 20, seed=7, reach=self.reach)

    def test_counts_and_groups(self):
        g = [p["group"] for p in self.planets]
        assert g.count("physical") == 20 and g.count("unphysical") == 20
        kinds = [p["kind"] for p in self.planets]
        assert kinds.count("deep") == 10 and kinds.count("long") == 10

    def test_ids_are_unique_and_sequential(self):
        assert [p["planet_id"] for p in self.planets] == list(range(1, 41))

    def test_same_seed_same_planets(self):
        again = it.draw_planets(self.t, 1.1, 1.19, 20, 20, seed=7, reach=self.reach)
        assert again == self.planets

    def test_different_seed_different_planets(self):
        other = it.draw_planets(self.t, 1.1, 1.19, 20, 20, seed=8, reach=self.reach)
        assert other != self.planets

    def test_periods_inside_search_limits(self):
        base = self.t[-1] - self.t[0]
        for p in self.planets:
            assert 0.5 <= p["period_days"] <= base / 2

    def test_every_planet_dips_at_least_twice(self):
        assert all(p["n_transits_in_data"] >= 2 for p in self.planets)

    def test_orbit_never_inside_the_star(self):
        assert all(p["a_over_rs"] >= it.MIN_A_OVER_RS for p in self.planets)

    def test_physical_planets_never_longer_than_physics_allows(self):
        for p in self.planets:
            if p["group"] == "physical":
                assert p["duration_hours"] <= p["max_physical_duration_hours"] * (1 + 1e-9)

    def test_physical_planets_use_the_stars_own_orbit_size(self):
        for p in self.planets:
            if p["group"] == "physical":
                assert p["a_over_rs"] == pytest.approx(
                    it.a_over_rs(p["period_days"], 1.1, 1.19))

    def test_deep_planets_are_far_deeper_than_physical_ones(self):
        deep = [p["radius_ratio"] for p in self.planets if p["kind"] == "deep"]
        phys = [p["radius_ratio"] for p in self.planets if p["group"] == "physical"]
        assert min(deep) >= it.K_DEEP[0] > max(phys)

    def test_long_planets_are_longer_than_pce_allows_but_inside_tls_reach(self):
        longs = [p for p in self.planets if p["kind"] == "long"]
        assert longs
        for p in longs:
            assert p["duration_hours"] >= it.LONG_OVER_PCE * p["pce_duration_max_hours"] * (1 - 1e-9)
            assert p["duration_hours"] <= it.LONG_TLS_SHARE * p["tls_duration_ceiling_hours"] * (1 + 1e-9)
            assert p["duration_inside_tls_range"] == "yes"
            assert it.LONG_K[0] <= p["radius_ratio"] <= it.LONG_K[1]
            assert p["impact_parameter"] <= it.LONG_B_MAX
            assert p["duration_ratio"] > 1.0

    def test_other_star_gives_other_orbit_sizes(self):
        small = it.draw_planets(self.t, 0.82, 0.92, 5, 0, seed=7)
        big = it.draw_planets(self.t, 1.1, 1.19, 5, 0, seed=7)
        assert small[0]["a_over_rs"] != big[0]["a_over_rs"]

    def test_empty_request_is_error(self):
        with pytest.raises(ValueError, match="at least one"):
            it.draw_planets(self.t, 1.1, 1.19, 0, 0, seed=1)

    def test_too_short_light_curve_is_error(self):
        with pytest.raises(ValueError, match="too few"):
            it.draw_planets(self.t[:5], 1.1, 1.19, 1, 0, seed=1)

    def test_empty_period_range_is_error(self):
        short = _time(days=0.8, gap=None)
        with pytest.raises(ValueError, match="empty"):
            it.draw_planets(short, 1.1, 1.19, 1, 0, seed=1)


class TestReach:
    def test_floor_is_below_ceiling_at_every_period(self):
        r = make_reach()
        for p in (0.7, 1, 2, 5, 10, 13):
            assert r.tls_duration_floor(p) < r.tls_duration_ceiling(p)

    def test_ceiling_uses_the_stars_upper_values(self):
        small = it.Reach(1.1, 1.0, 1.1, 1.19, 1.1, 1.19, 26.0, lambda p: 1.0)
        big = it.Reach(1.1, 1.0, 1.3, 1.19, 1.1, 1.4, 26.0, lambda p: 1.0)
        assert big.tls_duration_ceiling(5.0) > small.tls_duration_ceiling(5.0)

    def test_floor_uses_the_stars_lower_values(self):
        wide = it.Reach(1.1, 0.5, 1.1, 1.19, 0.6, 1.19, 26.0, lambda p: 1.0)
        tight = it.Reach(1.1, 1.0, 1.1, 1.19, 1.1, 1.19, 26.0, lambda p: 1.0)
        assert wide.tls_duration_floor(5.0) < tight.tls_duration_floor(5.0)

    def test_ceiling_is_never_more_than_12_percent_of_the_period_plus_allowance(self):
        r = it.Reach(1.1, 1.0, 1.1, 1.19, 1.1, 30.0, 26.0, lambda p: 1.0)   # absurdly big star
        for p in (0.5, 3.0, 12.0):
            assert r.tls_duration_ceiling(p) <= it.TLS_MAX_PERIOD_SHARE * p * 24 * (1 + p / 26.0) + 1e-9

    def test_allowance_grows_with_period(self):
        r = make_reach()
        ratios = [r.tls_duration_ceiling(p) / it._tls_t14_hours(p, r.mass_hi, r.radius_hi, False)
                  for p in (1.0, 5.0, 12.0)]
        assert ratios == sorted(ratios) and ratios[0] > 1.0

    def test_shortest_period_is_an_orbit_three_stellar_radii_across(self):
        r = make_reach()
        assert it.a_over_rs(r.tls_period_min(), MASS, RADIUS) == pytest.approx(3.0, rel=1e-6)

    def test_reach_reads_star_values_and_pce_zone(self):
        r = it.reach_from_pce(fake_pce(), 26.0)
        assert (r.mass_lo, r.mass_hi) == pytest.approx((MASS - 0.12, MASS + 0.14))
        assert (r.radius_lo, r.radius_hi) == pytest.approx((RADIUS - 0.06, RADIUS + 0.05))
        # the widest zone wins over the narrow one
        assert r.pce_duration_max(5.0) == pytest.approx(
            it._tls_t14_hours(5.0, MASS + 0.14, RADIUS + 0.05, small=False), rel=1e-3)

    @pytest.mark.parametrize("drop", ["stellar", "zone1", "zone2"])
    def test_missing_pce_data_is_error(self, drop):
        pce = fake_pce()
        pce["zone_map"].pop(drop)
        with pytest.raises(ValueError, match="cannot work out what TLS can reach"):
            it.reach_from_pce(pce, 26.0)

    def test_missing_uncertainty_is_error(self):
        pce = fake_pce()
        del pce["zone_map"]["stellar"]["mass_err_hi_msun"]
        with pytest.raises(ValueError, match="mass_err_hi_msun"):
            it.reach_from_pce(pce, 26.0)

    def test_bounds_that_are_not_positive_are_error(self):
        pce = fake_pce()
        pce["zone_map"]["stellar"]["mass_err_lo_msun"] = 5.0
        with pytest.raises(ValueError, match="not positive"):
            it.reach_from_pce(pce, 26.0)

    @pytest.mark.parametrize("period,k,b", [(1.0, 0.05, 0.0), (5.0, 0.1, 0.2), (11.0, 0.15, 0.1)])
    def test_orbit_for_a_wanted_dip_length_inverts_the_dip_length_rule(self, period, k, b):
        a = it.a_over_rs(period, MASS, RADIUS)
        dur = it.duration_hours(period, a, k, b)
        assert it.a_over_rs_for_duration(period, dur, k, b) == pytest.approx(a, rel=1e-9)

    def test_impossible_dip_length_is_error(self):
        with pytest.raises(ValueError, match="No orbit"):
            it.a_over_rs_for_duration(1.0, 30.0, 0.1, 0.0)    # longer than half the period

    def test_matches_tls_itself(self):
        tls_grid = pytest.importorskip("transitleastsquares.grid")
        r = make_reach()
        for p in (0.8, 2.0, 6.0, 12.0):
            for small, mass, radius in ((False, r.mass_hi, r.radius_hi), (True, r.mass_lo, r.radius_lo)):
                theirs = tls_grid.T14(R_s=radius, M_s=mass, P=p, small=small) * p * 24.0
                assert it._tls_t14_hours(p, mass, radius, small) == pytest.approx(theirs, rel=1e-6)
        periods = tls_grid.period_grid(R_star=RADIUS, M_star=MASS, time_span=26.0)
        assert r.tls_period_min() == pytest.approx(float(periods.min()), rel=0.01)


class TestLongRange:
    def test_range_exists_and_is_at_long_periods(self):
        r = make_reach()
        rng = it.long_period_range(r, 0.62, 13.0)
        assert rng is not None and 0.62 < rng[0] < rng[1] == 13.0
        for p in np.linspace(rng[0], rng[1], 25):
            assert it.LONG_TLS_SHARE * r.tls_duration_ceiling(p) >= it.LONG_OVER_PCE * r.pce_duration_max(p)

    def test_no_range_when_pce_allows_as_much_as_tls_can_measure(self):
        r = make_reach(widest_scale=1.6)          # PCE's zone as wide as TLS's ceiling
        assert it.long_period_range(r, 0.62, 13.0) is None

    def test_range_starts_at_the_same_share_of_the_data_length_for_any_data_length(self):
        # TLS's allowance depends on period / data length only, so the window scales with it.
        short = it.long_period_range(make_reach(26.0), 0.62, 13.0)
        long_ = it.long_period_range(make_reach(260.0), 0.62, 130.0)
        assert short is not None and long_ is not None
        assert long_[0] / 130.0 == pytest.approx(short[0] / 13.0, rel=0.05)


class TestDrawPlanetsWithReach:
    def setup_method(self):
        self.t = _time()
        self.base = float(self.t[-1] - self.t[0])
        self.reach = make_reach(self.base)

    def draw(self, n_phys=20, n_unphys=20, seed=7, reach="default", **kw):
        reach = self.reach if reach == "default" else reach
        return it.draw_planets(self.t, MASS, RADIUS, n_phys, n_unphys, seed, reach=reach, **kw)

    def test_no_planet_is_below_tls_shortest_period(self):
        floor = self.reach.tls_period_min() * it.TLS_PERIOD_MARGIN
        assert all(p["period_days"] >= floor for p in self.draw())

    def test_without_reach_all_unphysical_planets_are_deep_and_no_tls_columns(self):
        planets = self.draw(reach=None)
        assert {p["kind"] for p in planets if p["group"] == "unphysical"} == {"deep"}
        assert all("tls_duration_ceiling_hours" not in p for p in planets)

    def test_no_long_window_means_all_unphysical_planets_are_deep(self):
        planets = self.draw(reach=make_reach(self.base, widest_scale=1.6))
        assert {p["kind"] for p in planets if p["group"] == "unphysical"} == {"deep"}
        assert sum(p["group"] == "unphysical" for p in planets) == 20

    def test_range_flag_matches_floor_and_ceiling(self):
        for p in self.draw():
            inside = p["tls_duration_floor_hours"] <= p["duration_hours"] <= p["tls_duration_ceiling_hours"]
            assert p["duration_inside_tls_range"] == ("yes" if inside else "no")

    def test_every_planet_records_pce_widest_dip(self):
        for p in self.draw():
            assert p["pce_duration_max_hours"] == pytest.approx(self.reach.pce_duration_max(p["period_days"]))

    def test_physical_planets_stay_inside_pce_widest_dip(self):
        for p in self.draw():
            if p["group"] == "physical":
                assert p["duration_hours"] <= p["pce_duration_max_hours"]

    def test_long_planets_all_dip_at_least_twice_and_orbit_outside_the_star(self):
        for p in self.draw(n_phys=2, n_unphys=40):
            if p["kind"] == "long":
                assert p["n_transits_in_data"] >= 2 and p["a_over_rs"] >= it.MIN_A_OVER_RS

    def test_long_planets_keep_their_requested_dip_length_in_the_geometry(self):
        for p in self.draw(n_phys=2, n_unphys=20):
            if p["kind"] == "long":
                again = it.duration_hours(p["period_days"], p["a_over_rs"], p["radius_ratio"],
                                          p["impact_parameter"])
                assert again == pytest.approx(p["duration_hours"], rel=1e-9)

    def test_same_seed_gives_same_planets(self):
        assert self.draw(seed=3) == self.draw(seed=3)

    def test_odd_number_of_unphysical_planets_splits_deep_and_long(self):
        kinds = [p["kind"] for p in self.draw(n_phys=1, n_unphys=5)]
        assert kinds.count("long") == 2 and kinds.count("deep") == 3


class TestReachSummary:
    def test_summary_has_what_the_report_needs(self):
        r = make_reach()
        s = it.reach_summary(r, 0.62, 13.0, (3.5, 13.0))
        assert s["tls_period_min_days"] == pytest.approx(r.tls_period_min())
        assert s["long_planet_period_range_days"] == [3.5, 13.0]
        assert len(s["duration_limits"]) == 8
        assert s["duration_limits"][0]["period_days"] == pytest.approx(0.62)
        assert s["duration_limits"][-1]["tls_ceiling_hours"] == pytest.approx(r.tls_duration_ceiling(13.0))
        json.dumps(s)                                   # must be saveable

    def test_summary_records_no_long_range(self):
        assert it.reach_summary(make_reach(), 0.62, 13.0, None)["long_planet_period_range_days"] is None


class TestManifest:
    def test_columns_and_rows(self, tmp_path):
        t = _time()
        planets = it.draw_planets(t, 1.1, 1.19, 3, 2, seed=3, reach=make_reach(float(t[-1] - t[0])))
        for p in planets:
            p.update(star_id="TIC_4328", sector=38, depth_injected=0.001,
                     file=f"inj_{p['planet_id']:04d}.fits")
        path = tmp_path / "manifest.csv"
        it.write_manifest(path, planets)
        rows = list(csv.DictReader(open(path)))
        assert list(rows[0].keys()) == it.MANIFEST_COLUMNS
        assert len(rows) == 5
        assert {r["group"] for r in rows} == {"physical", "unphysical"}
        assert all(r["tls_duration_ceiling_hours"] and r["pce_duration_max_hours"] for r in rows)


class TestRunPce:
    def _stub(self, star, mass=1.1, radius=1.19, rc=0):
        def runner(cmd):
            out = Path(cmd[cmd.index("--output-dir") + 1])
            if rc == 0:
                (out / f"{star}.json").write_text(json.dumps(
                    {"star_id": star, "zone_map": {"stellar": {
                        "mass_msun": mass, "radius_rsun": radius}}}))
            return rc
        return runner

    def test_keeps_result_as_pce_zones(self, tmp_path):
        out = tmp_path / "o"
        res = it.run_pce("TIC_4328", 26.0, out, Path("py"), self._stub("TIC_4328"))
        assert res["zone_map"]["stellar"]["mass_msun"] == 1.1
        assert (out / "pce_zones.json").exists() and not (out / "TIC_4328.json").exists()

    def test_failed_step_is_error(self, tmp_path):
        with pytest.raises(RuntimeError, match="PCE step failed"):
            it.run_pce("TIC_4328", 26.0, tmp_path / "o", Path("py"),
                       self._stub("TIC_4328", rc=1))

    def test_wrong_star_is_error(self, tmp_path):
        def runner(cmd):
            out = Path(cmd[cmd.index("--output-dir") + 1])
            (out / "TIC_4328.json").write_text(json.dumps({"star_id": "TIC_99"}))
            return 0
        with pytest.raises(ValueError, match="expected"):
            it.run_pce("TIC_4328", 26.0, tmp_path / "o", Path("py"), runner)


class TestWithBatman:
    def setup_method(self):
        pytest.importorskip("batman")

    def _planet(self, **kw):
        a = it.a_over_rs(5.0, 1.0, 1.0)
        p = dict(period_days=5.0, t0_btjd=2459002.0, radius_ratio=0.05, a_over_rs=a,
                 impact_parameter=0.0, inclination_deg=90.0,
                 duration_hours=it.duration_hours(5.0, a, 0.05, 0.0))
        p.update(kw)
        return p

    def test_no_dip_outside_transit(self):
        t = _time(gap=None)
        m = it.transit_model(t, self._planet())
        assert m.max() == pytest.approx(1.0) and m.min() < 1.0
        assert np.all(m[np.abs(((t - 2459002.0 + 2.5) % 5.0) - 2.5) > 0.2] == 1.0)

    def test_depth_is_close_to_radius_ratio_squared(self):
        d = it.measured_depth(self._planet())
        assert 0.0025 < d < 0.0035       # k^2 = 0.0025, limb darkening deepens it

    def test_deeper_planet_gives_deeper_dip(self):
        assert it.measured_depth(self._planet(radius_ratio=0.1)) > it.measured_depth(self._planet())

    def test_dip_length_matches_formula(self):
        p = self._planet()
        t = np.arange(2459000.0, 2459010.0, CADENCE / 5)
        in_dip = it.transit_model(t, p) < 1.0
        first = t[in_dip & (t < 2459004.0)]
        measured = (first.max() - first.min()) * 24
        assert measured == pytest.approx(p["duration_hours"], rel=0.02)

    def test_injection_keeps_the_real_noise(self):
        rng = np.random.default_rng(0)
        t = _time(gap=None)
        flux = 1 + rng.normal(0, 3e-4, len(t))
        m = it.transit_model(t, self._planet())
        out = it.inject(flux, m)
        quiet = m == 1.0
        assert np.array_equal(out[quiet], flux[quiet])
        assert out[~quiet].mean() < flux[~quiet].mean()

    def test_length_mismatch_is_error(self):
        with pytest.raises(ValueError, match="same length"):
            it.inject(np.ones(10), np.ones(9))


class TestEndToEnd:
    """Whole run on a synthetic light curve, with a stand-in for PCE."""

    def test_run_writes_everything(self, tmp_path):
        pytest.importorskip("batman")
        lk = pytest.importorskip("lightkurve")
        import fetch_lightcurve as fl

        star, sector = "TIC_4328", 38
        t = _time()
        rng = np.random.default_rng(1)
        flux = 1 + rng.normal(0, 3e-4, len(t))
        err = np.full(len(t), 3e-4)
        lc_path = tmp_path / "TIC_4328_sector38_spoc120s_flat.fits"
        fl.build_flat_lightcurve(t, flux, err, "4328", sector).to_fits(str(lc_path), overwrite=True)

        log = tmp_path / "log.csv"
        _write_log(log, [dict(star_id=star, sector="38", status="complete",
                              verdict="inconclusive")])

        def runner(cmd):
            out = Path(cmd[cmd.index("--output-dir") + 1])
            (out / f"{star}.json").write_text(json.dumps(fake_pce(star=star)))
            return 0

        res = it.run(lc_path, n_physical=3, n_unphysical=2, seed=5,
                     out_root=tmp_path / "inj", log_csv=log, py_pce=Path("py"), runner=runner)
        out = res["out_dir"]
        assert out.name == "TIC_4328_sector38"
        rows = list(csv.DictReader(open(out / "manifest.csv")))
        assert len(rows) == 5
        assert all((out / r["file"]).exists() for r in rows)
        assert (out / "pce_zones.json").exists() and (out / "settings.json").exists()
        settings = json.loads((out / "settings.json").read_text())
        assert settings["seed"] == 5 and settings["stellar_mass_msun"] == 1.1
        assert settings["source_sha256"] == it.sha256_of(lc_path)
        reach = settings["tls_reach"]
        assert reach["tls_period_min_days"] > 0 and len(reach["duration_limits"]) == 8
        assert settings["n_long_planets"] == sum(r["kind"] == "long" for r in rows)
        assert all(r["tls_duration_ceiling_hours"] and r["duration_inside_tls_range"] in ("yes", "no")
                   for r in rows)
        assert all(float(r["period_days"]) >= reach["tls_period_min_days"] for r in rows)

        back, _, _ = it.read_lightcurve(out / rows[0]["file"])
        assert len(back) == len(t)

        # Re-running without --overwrite is refused; with it, it works.
        with pytest.raises(ValueError, match="already has injections"):
            it.run(lc_path, 3, 2, 5, out_root=tmp_path / "inj", log_csv=log,
                   py_pce=Path("py"), runner=runner)
        it.run(lc_path, 3, 2, 5, out_root=tmp_path / "inj", log_csv=log,
               py_pce=Path("py"), overwrite=True, runner=runner)

    def test_noisy_star_is_refused_before_any_work(self, tmp_path):
        pytest.importorskip("batman")
        pytest.importorskip("lightkurve")
        lc_path = tmp_path / "TIC_4328_sector38_spoc120s_flat.fits"
        lc_path.write_bytes(b"x")
        log = tmp_path / "log.csv"
        _write_log(log, [dict(star_id="TIC_4328", sector="38", status="complete",
                              verdict="core")])
        with pytest.raises(ValueError, match="not a quiet star"):
            it.run(lc_path, 1, 1, 1, out_root=tmp_path / "inj", log_csv=log,
                   py_pce=Path("py"), runner=lambda c: 0)
        assert not (tmp_path / "inj").exists()
