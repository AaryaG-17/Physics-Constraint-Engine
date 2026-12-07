"""Tests for experiments/fetch_lightcurve.py (no network; synthetic light curves)."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pytest

_SPEC = importlib.util.spec_from_file_location(
    "fetch_lightcurve",
    Path(__file__).resolve().parents[2] / "experiments" / "fetch_lightcurve.py",
)
fl = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(fl)


class TestIds:
    @pytest.mark.parametrize("raw", ["TIC_25155310", "TIC 25155310", "tic25155310", "25155310", " 25155310 "])
    def test_normalise_tic(self, raw):
        assert fl.normalise_tic(raw) == "25155310"

    @pytest.mark.parametrize("raw", ["WASP-17", "TIC_", "", "TIC_12ab"])
    def test_bad_id_is_hard_error(self, raw):
        with pytest.raises(ValueError):
            fl.normalise_tic(raw)

    def test_file_stem_matches_existing_naming(self):
        assert fl.file_stem("36734222", 9) == "TIC_36734222_sector09_spoc120s"


class TestSectors:
    def test_parse_labels(self):
        assert fl.sectors_from_labels(["TESS Sector 09", "TESS Sector 36"]) == [9, 36]

    def test_unreadable_label_is_error(self):
        with pytest.raises(ValueError):
            fl.sectors_from_labels(["something else"])

    def test_default_is_lowest(self):
        assert fl.choose_sector([36, 9, 63]) == 9

    def test_requested_sector_used(self):
        assert fl.choose_sector([9, 36], 36) == 36

    def test_missing_sector_is_hard_error(self):
        with pytest.raises(ValueError, match="not available"):
            fl.choose_sector([9, 36], 10)

    def test_no_sectors_is_hard_error(self):
        with pytest.raises(ValueError):
            fl.choose_sector([])


def _planet_lc(period, dur_h, depth, noise=3e-4, days=24.0, seed=1):
    rng = np.random.default_rng(seed)
    t = np.arange(0, days, 2 / 1440)
    drift = 1 + 0.004 * np.sin(2 * np.pi * t / 7.0)
    f = drift.copy()
    phase = ((t - 1.0 + 0.5 * period) % period) - 0.5 * period
    m = np.abs(phase) < dur_h / 48
    f[m] -= depth * drift[m]
    f += rng.normal(0, noise, t.size)
    return t, f, np.full(t.size, noise), phase


def _recovered_depth(t_out, f_out, period, dur_h):
    phase = ((t_out - 1.0 + 0.5 * period) % period) - 0.5 * period
    intr = np.abs(phase) < dur_h / 48 - 0.02
    oot = ~(np.abs(phase) < dur_h / 24)
    return 1 - np.median(f_out[intr]) / np.median(f_out[oot])


@pytest.mark.skipif(importlib.util.find_spec("wotan") is None, reason="wotan not installed")
class TestFlatten:
    @pytest.mark.parametrize("period,dur,depth", [
        (3.5235, 3.0, 0.0147),    # HD 209458b-like
        (3.7354, 4.35, 0.0106),   # WASP-17b-like
        (1.96, 2.0, 0.0010),      # shallow, short
    ])
    def test_keeps_the_transit(self, period, dur, depth):
        t, f, e, _ = _planet_lc(period, dur, depth)
        t2, f2, e2, _ = fl.flatten_flux(t, f, e)
        assert _recovered_depth(t2, f2, period, dur) == pytest.approx(depth, rel=0.15)

    def test_removes_the_slow_drift(self):
        t, f, e, _ = _planet_lc(3.5, 3.0, 0.0147)
        t2, f2, _, _ = fl.flatten_flux(t, f, e)
        assert np.std(f2[np.abs(((t2 - 1.0 + 1.75) % 3.5) - 1.75) > 0.2]) < 0.002

    def test_output_is_normalised_near_one(self):
        t, f, e, _ = _planet_lc(3.5, 3.0, 0.0147)
        _, f2, _, _ = fl.flatten_flux(t, f, e)
        assert np.median(f2) == pytest.approx(1.0, abs=1e-3)

    def test_flares_removed_but_dips_kept(self):
        t, f, e, _ = _planet_lc(3.5, 3.0, 0.0147)
        f = f.copy()
        f[1000] += 0.05
        t2, f2, _, info = fl.flatten_flux(t, f, e)
        assert info["flare_points_removed"] >= 1
        assert f2.min() < 1 - 0.01   # the transit is still there

    def test_error_bars_scaled_with_flux(self):
        t, f, e, _ = _planet_lc(3.5, 3.0, 0.0147)
        _, _, e2, _ = fl.flatten_flux(t, f, e)
        assert np.all(e2 > 0) and np.median(e2) == pytest.approx(3e-4, rel=0.05)

    def test_gap_in_data_is_handled(self):
        t, f, e, _ = _planet_lc(3.5, 3.0, 0.0147)
        keep = (t < 10) | (t > 12)
        t2, f2, _, _ = fl.flatten_flux(t[keep], f[keep], e[keep])
        assert len(t2) > 0.9 * keep.sum()

    def test_default_window_is_longer_than_zone1_durations(self):
        # PCE Zone 1 durations reach about 6 hr; window should be >= 3x that
        assert fl.DEFAULT_WINDOW_DAYS * 24 >= 3 * 6

    def test_all_nan_is_hard_error(self):
        t = np.arange(0, 5, 0.01)
        with pytest.raises(Exception):
            fl.flatten_flux(t, np.full(t.size, np.nan), np.ones(t.size))


@pytest.mark.skipif(importlib.util.find_spec("lightkurve") is None, reason="lightkurve not installed")
@pytest.mark.skipif(importlib.util.find_spec("wotan") is None, reason="wotan not installed")
def test_flat_file_round_trips_through_lightkurve(tmp_path):
    """The TLS runner reads files with lk.read(); check the flat file survives that."""
    import lightkurve as lk

    t, f, e, _ = _planet_lc(3.5, 3.0, 0.0147)
    t2, f2, e2, _ = fl.flatten_flux(t, f, e)
    path = tmp_path / "x_flat.fits"
    fl.build_flat_lightcurve(t2, f2, e2, "36734222", 9).to_fits(str(path), overwrite=True)
    back = lk.read(path).remove_nans()
    assert len(back) == len(t2)
    assert float(back.flux_err.value[0]) > 0
    assert float(back.time.value.max() - back.time.value.min()) == pytest.approx(t2.max() - t2.min())
