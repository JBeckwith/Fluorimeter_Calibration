import json

import numpy as np
import pytest
import yaml

import fluorcal
from fluorcal import (
    AcquisitionSettings, CalibrationError, CorrectionFunction, Measurement, MissingBlankError,
    Spectrum, apply_correction, build_correction_function, get_standard, load_manifest,
)
from fluorcal.cli import main as cli_main
from fluorcal.io import read_spectrum
from fluorcal.synthetic import make_synthetic_dataset, simulate_measurement, true_response
from fluorcal.standards import STANDARD_ORDER


# --------------------------------------------------------------------------- fixtures
@pytest.fixture(scope="module")
def dataset(tmp_path_factory):
    return make_synthetic_dataset(tmp_path_factory.mktemp("synth"), seed=3)


@pytest.fixture(scope="module")
def cal(dataset):
    return load_manifest(dataset)


@pytest.fixture(scope="module")
def cf(cal):
    return build_correction_function(cal.measurements)


SETTINGS = dict(excitation_slit_nm=2, emission_slit_nm=2, integration_time_s=0.5, n_scans=1,
                intensity_units="cps", signal_mode="S1/R1", instrument_emission_correction="off")


def _meas(key, rng, **kw):
    wl, s, b = simulate_measurement(key, rng, **kw)
    st = AcquisitionSettings({**SETTINGS, "excitation_nm": get_standard(key).excitation_nm})
    return Measurement(Spectrum(wl, s, "s"), Spectrum(wl, b, "b"), st, AcquisitionSettings(dict(st.values)), name=key)


# --------------------------------------------------------------------------- standards
def test_table_iii_matches_table_ii():
    expected = {"tryptophan": (310, 428), "alpha-NPO": (364, 486), "TPB": (390, 570),
                "coumarin153": (486, 678), "DCM": (556, 736), "LDS751": (646, 844)}
    for k, rng in expected.items():
        s = get_standard(k)
        assert s.useful_range_nm == rng
        assert np.all(np.diff(s.wavelength_nm) == 2)
        assert 0.09 <= s.intensity.min() and s.intensity.max() <= 1.0
    assert get_standard("C153").key == "coumarin153"
    assert get_standard("lds 751").key == "LDS751"
    # spot values from Table III
    assert get_standard("tryptophan")(np.array([350.0]))[0] == pytest.approx(1.000)
    assert get_standard("LDS751")(np.array([844.0]))[0] == pytest.approx(0.092)
    assert np.isnan(get_standard("DCM")(np.array([500.0]))[0])


def test_raman_position():
    # water O-H Raman for 265 nm excitation is ~291 nm
    assert get_standard("tryptophan").expected_raman_nm() == pytest.approx(291.2, abs=0.5)


# --------------------------------------------------------------------------- recovery
def test_recovers_true_response(cf):
    truth = 1 / true_response(cf.wavelength)
    ratio = cf.cf / truth
    ratio /= np.median(ratio)
    core = (cf.wavelength >= 310) & (cf.wavelength <= 780)
    assert np.max(np.abs(ratio[core] - 1)) < 0.02
    assert cf.report.ok and not cf.report.warnings
    assert cf.cf.min() == pytest.approx(1.0)
    assert cf.range == (310, 844)
    for ov in cf.overlaps:
        assert 0.3 < ov.reduced_chi2 < 3, ov.describe()


def test_empirical_noise_model(cal):
    cf2 = build_correction_function(cal.measurements, noise_model="empirical")
    truth = 1 / true_response(cf2.wavelength)
    r = cf2.cf / truth
    r /= np.median(r)
    core = (cf2.wavelength >= 310) & (cf2.wavelength <= 780)
    assert np.max(np.abs(r[core] - 1)) < 0.03


def test_independent_of_relative_brightness():
    """The scale of each standard (concentration, lamp, QY) must not matter."""
    rng = np.random.default_rng(0)
    peaks = dict(zip(STANDARD_ORDER, [2e5, 9e5, 5e5, 1.5e6, 3e5, 6e5]))
    meas = {k: _meas(k, rng, peak_cps=peaks[k]) for k in STANDARD_ORDER}
    cfa = build_correction_function(meas)
    truth = 1 / true_response(cfa.wavelength)
    r = cfa.cf / truth
    r /= np.median(r)
    core = (cfa.wavelength >= 310) & (cfa.wavelength <= 780)
    assert np.max(np.abs(r[core] - 1)) < 0.02


def test_different_grids_per_standard():
    rng = np.random.default_rng(5)
    meas = {k: _meas(k, rng, step=2.0 if i % 2 else 1.0) for i, k in enumerate(STANDARD_ORDER)}
    cfa = build_correction_function(meas)
    assert np.allclose(np.diff(cfa.wavelength), 1.0)


def test_apply_recovers_standard_shape(dataset, cf):
    d = dataset.parent / "data"
    st = AcquisitionSettings({**SETTINGS, "excitation_nm": 400})
    m = Measurement(read_spectrum(d / "unknown_sample.csv"), read_spectrum(d / "unknown_blank_methanol.csv"),
                    st, AcquisitionSettings(dict(st.values)), name="unknown")
    res = apply_correction(m, cf, crop=True)
    std = get_standard("coumarin153")
    sel = (res.wavelength >= 486) & (res.wavelength <= 678)
    ref = std(res.wavelength[sel])
    got = res.intensity[sel] / np.max(res.intensity[sel])
    assert np.max(np.abs(got - ref)) < 0.03
    nu, inu = res.wavenumber()
    assert np.all(np.diff(nu) > 0) and np.nanmax(inu) == pytest.approx(1)


# --------------------------------------------------------------------------- insistence
def test_blank_is_mandatory():
    sp = Spectrum(np.arange(10.0), np.ones(10))
    with pytest.raises(MissingBlankError):
        Measurement(sp, None)


def test_missing_standard_is_error(cal):
    partial = {k: v for k, v in cal.measurements.items() if k != "TPB"}
    with pytest.raises(CalibrationError, match="Missing standard"):
        build_correction_function(partial)
    with pytest.raises(CalibrationError, match="contiguous"):
        build_correction_function(partial, require_all=False)
    sub = {k: cal.measurements[k] for k in ("TPB", "coumarin153", "DCM")}
    cf_sub = build_correction_function(sub, require_all=False)
    assert cf_sub.range == (390, 736)


def test_blank_settings_must_match():
    rng = np.random.default_rng(1)
    meas = {k: _meas(k, rng) for k in STANDARD_ORDER}
    m = meas["DCM"]
    meas["DCM"] = Measurement(m.sample, m.blank, m.sample_settings,
                              AcquisitionSettings({**m.blank_settings.values, "integration_time_s": 1.0}), name="DCM")
    with pytest.raises(CalibrationError, match="integration_time_s"):
        build_correction_function(meas)
    # settings recorded for the sample only also count as unconfirmed
    meas["DCM"] = Measurement(m.sample, m.blank, m.sample_settings, AcquisitionSettings(), name="DCM")
    with pytest.raises(CalibrationError, match="recorded for only one"):
        build_correction_function(meas)


def test_blank_grid_must_match():
    rng = np.random.default_rng(2)
    meas = {k: _meas(k, rng) for k in STANDARD_ORDER}
    m = meas["TPB"]
    short = Spectrum(m.blank.wavelength[:-5], m.blank.intensity[:-5], "short blank")
    meas["TPB"] = Measurement(m.sample, short, m.sample_settings, m.blank_settings, name="TPB")
    with pytest.raises(CalibrationError, match="same range"):
        build_correction_function(meas)


def test_instrument_correction_on_is_error():
    rng = np.random.default_rng(4)
    meas = {k: _meas(k, rng) for k in STANDARD_ORDER}
    m = meas["DCM"]
    s = AcquisitionSettings({**m.sample_settings.values, "instrument_emission_correction": "on"})
    meas["DCM"] = Measurement(m.sample, m.blank, s, AcquisitionSettings(dict(s.values)), name="DCM")
    with pytest.raises(CalibrationError, match="built-in emission correction"):
        build_correction_function(meas)


def test_wrong_blank_gives_overlap_warning():
    """A blank from the wrong session (much higher background) must be noticed."""
    rng = np.random.default_rng(6)
    meas = {k: _meas(k, rng) for k in STANDARD_ORDER}
    m = meas["coumarin153"]
    bad_blank = Spectrum(m.blank.wavelength, m.blank.intensity + 0.04 * np.max(m.sample.intensity)
                         * np.linspace(0, 1, len(m.blank)), "wrong blank")
    meas["coumarin153"] = Measurement(m.sample, bad_blank, m.sample_settings, m.blank_settings, name="coumarin153")
    cfx = build_correction_function(meas)
    assert any("overlap" in w.subject for w in cfx.report.warnings)


def test_mismatched_emission_slit_across_standards_warns():
    rng = np.random.default_rng(7)
    meas = {k: _meas(k, rng) for k in STANDARD_ORDER}
    m = meas["LDS751"]
    s = AcquisitionSettings({**m.sample_settings.values, "emission_slit_nm": 5})
    meas["LDS751"] = Measurement(m.sample, m.blank, s, AcquisitionSettings(dict(s.values)), name="LDS751")
    cfx = build_correction_function(meas)
    assert any("emission_slit_nm" in w.message for w in cfx.report.warnings)


def test_apply_refuses_extrapolation(cf):
    wl = np.arange(250, 400, 1.0)
    st = AcquisitionSettings({**SETTINGS, "excitation_nm": 240})
    m = Measurement(Spectrum(wl, 100 + wl), Spectrum(wl, np.full(wl.size, 10.0)), st,
                    AcquisitionSettings(dict(st.values)))
    with pytest.raises(CalibrationError, match="outside"):
        apply_correction(m, cf)
    res = apply_correction(m, cf, crop=True)
    assert res.wavelength[0] == 310


def test_apply_warns_on_different_emission_slit(cf):
    wl = np.arange(450, 650, 1.0)
    st = AcquisitionSettings({**SETTINGS, "excitation_nm": 400, "emission_slit_nm": 5})
    m = Measurement(Spectrum(wl, 1000 + wl), Spectrum(wl, np.full(wl.size, 10.0)), st,
                    AcquisitionSettings(dict(st.values)))
    res = apply_correction(m, cf)
    assert any("emission_slit_nm" in w.message for w in res.report.warnings)


# --------------------------------------------------------------------------- io
def test_cf_roundtrip(tmp_path, cf):
    p = tmp_path / "cf.csv"
    cf.save(p)
    back = CorrectionFunction.load(p)
    assert np.allclose(back.cf, cf.cf, rtol=1e-6)
    assert np.allclose(back.sigma, cf.sigma, rtol=1e-6)
    assert back.settings["emission_slit_nm"] == "2.0"


@pytest.mark.parametrize("text,delim", [
    ("Title line\nWavelength (nm),Intensity (cps)\n300,1\n301,2\n302,3\n303,4\n\nMethod: blah, 3\n", ","),
    ("300\t1\n301\t2\n302\t3\n303\t4\n", "\t"),
    ("# comment\n 300  1\n 301  2\n 302 3\n 303 4\n", None),
    ("x;y\n303;4\n302;3\n301;2\n300;1\n", ";"),
])
def test_reader_formats(tmp_path, text, delim):
    p = tmp_path / "s.txt"
    p.write_text(text)
    sp = read_spectrum(p)
    assert np.allclose(sp.wavelength, [300, 301, 302, 303])
    assert np.allclose(sp.intensity, [1, 2, 3, 4])


def test_reader_cary_style_pairs(tmp_path):
    p = tmp_path / "cary.csv"
    p.write_text("scan1,,scan2,\nWavelength (nm),Intensity (a.u.),Wavelength (nm),Intensity (a.u.)\n"
                 "300,1,300,10\n301,2,301,20\n302,3,302,30\n\nscan1 method\nfoo\n")
    sp = read_spectrum(p, wavelength_column=2, intensity_column=3)
    assert np.allclose(sp.intensity, [10, 20, 30])


def test_manifest_without_blank_is_rejected(tmp_path, dataset):
    doc = yaml.safe_load(dataset.read_text())
    del doc["standards"]["DCM"]["blank"]
    p = dataset.parent / "bad.yaml"
    p.write_text(yaml.safe_dump(doc))
    with pytest.raises(MissingBlankError):
        load_manifest(p)


def test_template_lists_all_standards(tmp_path):
    p = fluorcal.write_template(tmp_path / "t.yaml")
    doc = yaml.safe_load(p.read_text())
    assert [get_standard(k).key for k in doc["standards"]] == list(STANDARD_ORDER)


# --------------------------------------------------------------------------- CLI
def test_cli_build_and_apply(tmp_path, dataset):
    out = tmp_path / "out"
    assert cli_main(["build", str(dataset), "-o", str(out)]) == 0
    assert (out / "correction_function.csv").exists()
    rep = json.loads((out / "calibration_report.json").read_text())
    assert len(rep["overlaps"]) == 5
    d = dataset.parent / "data"
    o2 = tmp_path / "unk.csv"
    assert cli_main(["apply", "--cf", str(out / "correction_function.csv"), "--sample", str(d / "unknown_sample.csv"),
                     "--blank", str(d / "unknown_blank_methanol.csv"), "--excitation", "400", "--crop",
                     "-o", str(o2)]) == 0
    assert o2.exists()
    assert cli_main(["standards"]) == 0
