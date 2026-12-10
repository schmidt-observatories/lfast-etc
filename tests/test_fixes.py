"""Fixes ahead of the proposal tournament: sky path, red Bench limit, inputs that used to give
silently wrong numbers, and read planning."""
import numpy as np
import pytest

from lfast_etc import LFASTETC, Source, Telescope, Instrument, list_instruments, Sky

SUN = Source.blackbody(5800, 19, "V")


# ---- the sky radiance is already at the ground: no second pass through the atmosphere ----
@pytest.mark.parametrize("lsf", [None, "gaussian"])
def test_sky_path_carries_no_atmosphere(lsf):
    etc = LFASTETC("bench_r1800", lsf=lsf)
    tel, ins, w = etc.telescope, etc.instrument, etc.wavelength
    m = (w > 540) & (w < 560)                                  # clean continuum window
    c = tel.throughput_cascade(w, path="sky")
    hardware = c["cumulative"][-1] / c["stages"][0]["transmission"]     # everything but the atmosphere
    expected = (etc.sky_radiance()  * hardware * tel.total_area_m2 * tel.fiber_solid_angle_arcsec2
                * ins.efficiency * ins.qe * etc.delta_lambda / etc.n_pix)
    np.testing.assert_allclose(etc.sky_rate_per_pixel()[m], expected[m], rtol=0.02)
    # and it is brighter than the old double-attenuated value by 1 / transmission (~17% at 550 nm)
    old = expected * etc.sky.transmission(w)
    assert 1.12 < np.median(etc.sky_rate_per_pixel()[m] / old[m]) < 1.25


def test_sky_fix_leaves_the_source_alone_and_costs_0p07_mag_at_550_nm():
    etc = LFASTETC("bench_r1800")
    w = etc.wavelength
    expected = (SUN.photon_flux(w) * etc.telescope.kopt(w) * etc.telescope.total_area_m2
                * etc.instrument.efficiency * etc.instrument.qe * etc.delta_lambda)
    m = (w > 540) & (w < 560)
    np.testing.assert_allclose(etc.star_rate(SUN)[m], expected[m], rtol=0.02)
    assert etc.limiting_magnitude(SUN, 3600, 10, wavelength=550.0) == pytest.approx(19.725, abs=0.01)   # 19.792 before the fix
    assert etc.snr(SUN, 900).at(550.0)["snr"] == pytest.approx(8.2, abs=0.1)                             # 8.54 before


# ---- Bench presets stop at 870 nm (dichroic transition; flat placeholder QE beyond) ----
def test_bench_presets_stop_at_870_nm():
    bench = [n for n in list_instruments() if n.startswith("bench_")]
    assert len(bench) == 14 and "bench_860_30p9_o1" not in bench        # 996-1164 nm: silicon is blind there
    for n in bench:
        assert Instrument.from_preset(n).wavelength_max_nm <= 870
    assert LFASTETC("bench_740vph_o1").wavelength.max() <= 870
    with pytest.raises(ValueError):
        LFASTETC("bench_740vph_o1", wavelength_min_nm=900, wavelength_max_nm=950)


# ---- an engine cannot go stale: its inputs and cached arrays are immutable ----
def test_engine_inputs_are_immutable():
    tel, ins, sky = Telescope(20), Instrument.from_preset("bench_r1800"), Sky()
    etc = LFASTETC(ins, telescope=tel, sky=sky)
    before = etc.snr(SUN, 900).snr.copy()
    for obj, name, value in [(tel, "n_telescopes", 40), (tel, "seeing_arcsec", 0.5), (ins, "qe", 0.1),
                             (ins, "read_noise", 0.0), (sky, "scale", 0.0), (etc, "instrument", ins),
                             (etc, "apply_extinction", True)]:
        with pytest.raises(AttributeError, match="immutable"):
            setattr(obj, name, value)
    res = etc.snr(SUN, 900)
    for arr in (etc.throughputs()["star"], etc.throughputs()["sky"], etc.wavelength, res.n_sky_pix,
                etc.sky_rate_per_pixel(), tel._kopt[1], sky._flux):
        with pytest.raises(ValueError, match="read-only"):
            arr[0] = 0.0
    np.testing.assert_array_equal(etc.snr(SUN, 900).snr, before)
    # the supported way: a new object
    assert LFASTETC(ins.replace(read_noise=0.0), telescope=Telescope(40)).snr(SUN, 900).snr[100] > before[100]


# ---- inputs that used to return a number now raise ----
def test_bad_inputs_raise():
    etc = LFASTETC("bench_r1800")
    for bad in ([-1.0, 900.0], [np.nan], [np.inf]):
        with pytest.raises(ValueError, match="exptimes"):
            etc.snr_grid(SUN, [15, 19], bad)
    with pytest.raises(ValueError, match="mags"):
        etc.snr_grid(SUN, [15, np.nan], [900])
    with pytest.raises(ValueError, match="mags"):
        etc.exptime_vs_mag(SUN, [np.inf], 10)
    with pytest.raises(ValueError, match="kind"):
        Source.flat(20, kind="typo")
    wl = np.linspace(400, 900, 50)
    for flux in (-np.ones_like(wl), np.where(wl > 600, np.nan, 1.0)):
        with pytest.raises(ValueError, match="flux"):
            Source.from_arrays(wl, flux, mag=15)
    for qe in (lambda w: 1.5 + 0 * np.asarray(w), lambda w: np.full(np.shape(w), np.nan), lambda w: -0.1 + 0 * np.asarray(w)):
        with pytest.raises(ValueError, match="qe"):
            LFASTETC(Instrument.from_preset("bench_r1800", qe=qe))
    with pytest.raises(ValueError, match="oversample"):
        LFASTETC("bench_r1800", oversample=2.5)


def test_apply_extinction_is_not_silently_ignored():
    with pytest.raises(ValueError, match="apply_extinction"):
        LFASTETC("bench_r1800", apply_extinction=True)                  # default lsf="gaussian"
    off, on = (LFASTETC("bench_r1800", lsf=None, apply_extinction=x) for x in (False, True))
    assert np.all(on.star_rate(SUN) < off.star_rate(SUN))
    LFASTETC("bench_r1800", grid="uniform", apply_extinction=True)      # a uniform grid is boxcar-only


# ---- read planning: saturation and the minimum read time in one place ----
def test_read_plan_reconciles_saturation_with_the_minimum_read():
    etc = LFASTETC("cshell_r18000")                                      # bare fiber, 8 s Fowler minimum
    bright = Source.blackbody(4800, 0, "J")
    plan = etc.read_plan(bright, 300)
    assert plan["max_reads"] == 37 and plan["n_exp"] > 37 and not plan["feasible"]
    assert plan["read_time_s"] < plan["min_read_time_s"] == 8.0 and "too bright" in plan["reason"]
    with pytest.raises(ValueError, match="no feasible read plan"):
        etc.reads_needed(bright, 300)
    ok = etc.read_plan(Source.blackbody(4800, 3, "J"), 300)
    assert ok["feasible"] and ok["reason"] == "" and ok["n_exp"] == etc.reads_needed(Source.blackbody(4800, 3, "J"), 300)
    assert ok["n_exp"] > 1 and ok["peak_e_per_pixel"] <= ok["limit_e"] == 0.8 * etc.instrument.full_well
    assert not etc.snr(Source.blackbody(4800, 3, "J"), 300, n_exp=ok["n_exp"]).saturated.any()
    short = etc.read_plan(Source.blackbody(4800, 12, "J"), 5)             # shorter than one minimum read
    assert short["max_reads"] == 0 and not short["feasible"] and "shorter" in short["reason"]
    free = LFASTETC(Instrument.from_preset("bench_r1800", min_exptime=0.0)).read_plan(SUN, 900)
    assert free["max_reads"] is None and free["feasible"] and free["n_exp"] == 1
