import json
from dataclasses import replace

import numpy as np
import pytest
import yaml

import fluorcal
from fluorcal import (
    Absorption, AcquisitionSettings, CalibrationError, CorrectionFunction, Measurement, MissingBlankError,
    Spectrum, apply_correction, build_correction_function, get_standard, load_manifest,
)
from fluorcal.cli import main as cli_main
from fluorcal.io import read_measurement, read_spectrum
from fluorcal.synthetic import make_synthetic_dataset, simulate_absorption, simulate_measurement, true_response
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


def _worst_deviation(cf) -> float:
    """Largest relative deviation of ``cf`` from the simulated truth (shape only), 310-780 nm."""
    r = cf.cf * true_response(cf.wavelength)
    core = (cf.wavelength >= 310) & (cf.wavelength <= 780)
    return float(np.max(np.abs(r[core] / np.median(r) - 1)))


SETTINGS = dict(excitation_slit_nm=2, emission_slit_nm=2, integration_time_s=0.5, n_scans=1,
                intensity_units="cps", signal_mode="S1/R1", instrument_emission_correction="off",
                excitation_polariser="none", emission_polariser="none")


@pytest.fixture(scope="module")
def corrected(dataset, cf):
    """The simulated test sample (coumarin 153), corrected with ``cf``."""
    d = dataset.parent / "data"
    m = read_measurement(d / "unknown_sample.csv", d / "unknown_blank_methanol.csv",
                         {**SETTINGS, "excitation_nm": 400}, name="unknown")
    return apply_correction(m, cf, crop=True)


def _absorption(key, rng, a_ex=0.04):
    wa, a_sol, a_blank = simulate_absorption(key, rng, absorbance_at_excitation=a_ex)
    return Absorption(Spectrum(wa, a_sol, "abs"), Spectrum(wa, a_blank, "abs blank"))


def _meas(key, rng, **kw):
    wl, s, b = simulate_measurement(key, rng, **kw)
    st = {**SETTINGS, "excitation_nm": get_standard(key).excitation_nm}
    return Measurement.recorded_identically(Spectrum(wl, s, "s"), Spectrum(wl, b, "b"), st,
                                            absorption=_absorption(key, rng), name=key)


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
    assert _worst_deviation(cf) < 0.02
    assert cf.report.ok and not cf.report.warnings
    assert cf.cf.min() == pytest.approx(1.0)
    assert cf.range == (310, 844)
    for ov in cf.overlaps:
        assert 0.3 < ov.reduced_chi2 < 3, ov.describe()


def test_empirical_noise_model(cal):
    assert _worst_deviation(build_correction_function(cal.measurements, noise_model="empirical")) < 0.03


def test_independent_of_relative_brightness():
    """The scale of each standard (concentration, lamp, QY) must not matter."""
    rng = np.random.default_rng(0)
    peaks = dict(zip(STANDARD_ORDER, [2e5, 9e5, 5e5, 1.5e6, 3e5, 6e5]))
    meas = {k: _meas(k, rng, peak_cps=peaks[k]) for k in STANDARD_ORDER}
    assert _worst_deviation(build_correction_function(meas)) < 0.02


def test_different_grids_per_standard():
    rng = np.random.default_rng(5)
    meas = {k: _meas(k, rng, step=2.0 if i % 2 else 1.0) for i, k in enumerate(STANDARD_ORDER)}
    cfa = build_correction_function(meas)
    assert np.allclose(np.diff(cfa.wavelength), 1.0)


def test_apply_recovers_standard_shape(corrected):
    res = corrected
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
    meas["DCM"] = replace(m, blank_settings=AcquisitionSettings({**m.blank_settings.values, "integration_time_s": 1.0}))
    with pytest.raises(CalibrationError, match="integration_time_s"):
        build_correction_function(meas)
    # settings are mandatory: recording them for the sample only is an error
    meas["DCM"] = replace(m, blank_settings=AcquisitionSettings())
    with pytest.raises(CalibrationError, match="not recorded for the blank"):
        build_correction_function(meas)
    meas["DCM"] = replace(m, sample_settings=AcquisitionSettings({"excitation_nm": 460}),
                          blank_settings=AcquisitionSettings({"excitation_nm": 460}))
    with pytest.raises(CalibrationError, match="sample and its blank: excitation_slit_nm"):
        build_correction_function(meas)


def test_blank_grid_must_match():
    rng = np.random.default_rng(2)
    meas = {k: _meas(k, rng) for k in STANDARD_ORDER}
    m = meas["TPB"]
    short = Spectrum(m.blank.wavelength[:-5], m.blank.intensity[:-5], "short blank")
    meas["TPB"] = replace(m, blank=short)
    with pytest.raises(CalibrationError, match="same range"):
        build_correction_function(meas)


def test_instrument_correction_on_is_error():
    rng = np.random.default_rng(4)
    meas = {k: _meas(k, rng) for k in STANDARD_ORDER}
    m = meas["DCM"]
    s = AcquisitionSettings({**m.sample_settings.values, "instrument_emission_correction": "on"})
    meas["DCM"] = replace(m, sample_settings=s, blank_settings=AcquisitionSettings(dict(s.values)))
    with pytest.raises(CalibrationError, match="built-in emission correction"):
        build_correction_function(meas)


def test_wrong_blank_gives_overlap_warning():
    """A blank from the wrong session (much higher background) must be noticed."""
    rng = np.random.default_rng(6)
    meas = {k: _meas(k, rng) for k in STANDARD_ORDER}
    m = meas["coumarin153"]
    bad_blank = Spectrum(m.blank.wavelength, m.blank.intensity + 0.04 * np.max(m.sample.intensity)
                         * np.linspace(0, 1, len(m.blank)), "wrong blank")
    meas["coumarin153"] = replace(m, blank=bad_blank)
    cfx = build_correction_function(meas)
    assert any("overlap" in w.subject for w in cfx.report.warnings)


def test_mismatched_emission_slit_across_standards_warns():
    rng = np.random.default_rng(7)
    meas = {k: _meas(k, rng) for k in STANDARD_ORDER}
    m = meas["LDS751"]
    s = AcquisitionSettings({**m.sample_settings.values, "emission_slit_nm": 5})
    meas["LDS751"] = replace(m, sample_settings=s, blank_settings=AcquisitionSettings(dict(s.values)))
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
    args = ["apply", "--cf", str(out / "correction_function.csv"), "--sample", str(d / "unknown_sample.csv"),
            "--blank", str(d / "unknown_blank_methanol.csv"), "--excitation", "400", "--crop", "-o", str(o2)]
    assert cli_main(args) == 1  # settings not recorded
    assert not o2.exists()
    # the calibration manifest's common_settings can be reused as the record
    assert cli_main(args + ["--settings", str(dataset)]) == 0
    assert o2.exists()
    # or a plain mapping, with --setting overriding it
    s = tmp_path / "settings.yaml"
    s.write_text(yaml.safe_dump({k: v for k, v in SETTINGS.items()}))
    assert cli_main(args + ["--settings", str(s), "--setting", "n_scans=2"]) == 0
    assert cli_main(["standards"]) == 0


# --------------------------------------------------------------------------- regressions (code review)
def test_disjoint_overlap_coverage_is_a_clear_error():
    """Each scan reaching into the overlap, but not the same part of it, used to crash."""
    rng = np.random.default_rng(8)
    meas = {k: _meas(k, rng) for k in STANDARD_ORDER}
    for key, keep in (("tryptophan", lambda w: w <= 380), ("alpha-NPO", lambda w: w >= 400)):
        m = meas[key]
        sel = keep(m.sample.wavelength)
        meas[key] = replace(m, sample=Spectrum(m.sample.wavelength[sel], m.sample.intensity[sel], "s"),
                            blank=Spectrum(m.blank.wavelength[sel], m.blank.intensity[sel], "b"))
    with pytest.raises(CalibrationError, match="share only"):
        build_correction_function(meas)


@pytest.mark.parametrize("bad", [950, 200, "peak"])
def test_bad_normalisation_is_rejected(cal, bad):
    with pytest.raises(ValueError, match="normalise"):
        build_correction_function(cal.measurements, normalise=bad)


def test_normalise_at_wavelength(cal):
    cfn = build_correction_function(cal.measurements, normalise=500)
    assert cfn(500.0) == pytest.approx(1.0)


def test_clipping_detection():
    from fluorcal.validation import validate_measurement

    wl = np.arange(400, 600.0)
    st = AcquisitionSettings({"excitation_nm": 380})
    smooth_low = np.round(20 * np.exp(-0.5 * ((wl - 500) / 30) ** 2))   # integer counts, ties at the top
    rep = validate_measurement(Measurement.recorded_identically(Spectrum(wl, smooth_low), Spectrum(wl, 0 * wl), st))
    assert not any("saturated" in w.message for w in rep.warnings)
    rng = np.random.default_rng(0)
    clipped = np.minimum(rng.poisson(1e6 * np.exp(-0.5 * ((wl - 500) / 30) ** 2)), 9e5).astype(float)
    rep = validate_measurement(Measurement.recorded_identically(Spectrum(wl, clipped), Spectrum(wl, 0 * wl + 50), st))
    assert any("saturated" in w.message for w in rep.warnings)


def test_reader_restart_in_any_column(tmp_path):
    p = tmp_path / "two_scans.csv"
    rows = [(300, 1), (301, 2), (302, 3), (303, 4), (300, 5), (301, 6)]
    p.write_text("a,b,x,y\n" + "".join(f"0,0,{w},{i}\n" for w, i in rows))
    sp = read_spectrum(p, wavelength_column=2, intensity_column=3)
    assert np.allclose(sp.wavelength, [300, 301, 302, 303])


def test_integer_settings_accept_float_strings():
    assert AcquisitionSettings({"n_scans": "2.0"}).get("n_scans") == 2


def test_oversized_smoothing_window_does_not_crash(cal):
    cfs = build_correction_function(cal.measurements, smooth_window_nm=5000)
    assert np.all(np.isfinite(cfs.cf))


def test_apply_with_no_overlap_reports_why(cf):
    wl = np.arange(200, 300, 1.0)
    m = Measurement.recorded_identically(Spectrum(wl, 100 + wl), Spectrum(wl, 0 * wl + 10),
                                         {**SETTINGS, "excitation_nm": 190})
    with pytest.raises(CalibrationError, match="Fewer than 3 points"):
        apply_correction(m, cf, crop=True)


# --------------------------------------------------------------------------- absorption spectra
def _std_set(seed=10, **overrides):
    rng = np.random.default_rng(seed)
    meas = {k: _meas(k, rng) for k in STANDARD_ORDER}
    for k, fn in overrides.items():
        meas[k] = fn(meas[k])
    return meas


def test_absorption_is_mandatory_for_standards():
    meas = _std_set(DCM=lambda m: replace(m, absorption=None))
    with pytest.raises(CalibrationError, match="No absorption spectra"):
        build_correction_function(meas)
    with pytest.raises(fluorcal.MissingAbsorptionError):
        Absorption(Spectrum(np.arange(10.0), np.ones(10)), None)


def test_absorbance_read_from_spectra(cf):
    a = cf.metadata["absorbance_at_excitation"]
    assert set(a) == set(STANDARD_ORDER)
    for v in a.values():
        assert v == pytest.approx(0.04, abs=0.003)


@pytest.mark.parametrize("a_ex,expect", [(0.12, "> 0.1"), (0.07, "paper used")])
def test_high_absorbance_warns(a_ex, expect):
    meas = _std_set(TPB=lambda m: replace(m, absorption=_absorption("TPB", np.random.default_rng(0), a_ex)))
    cfx = build_correction_function(meas)
    assert any(expect in w.message and w.subject == "TPB" for w in cfx.report.warnings)


def test_absorption_must_cover_excitation():
    def cut(m):
        a = m.absorption
        sel = a.sample.wavelength >= 300
        return replace(m, absorption=Absorption(Spectrum(a.sample.wavelength[sel], a.sample.intensity[sel]),
                                                Spectrum(a.blank.wavelength[sel], a.blank.intensity[sel])))
    with pytest.raises(CalibrationError, match="do not include the excitation"):
        build_correction_function(_std_set(tryptophan=cut))


def test_absorption_grids_must_match():
    def mismatch(m):
        a = m.absorption
        return replace(m, absorption=Absorption(a.sample, Spectrum(a.blank.wavelength[:-3], a.blank.intensity[:-3])))
    with pytest.raises(CalibrationError, match="Absorption spectra"):
        build_correction_function(_std_set(DCM=mismatch))


def test_swapped_absorption_files_are_an_error():
    swap = lambda m: replace(m, absorption=Absorption(m.absorption.blank, m.absorption.sample))  # noqa: E731
    with pytest.raises(CalibrationError, match="swapped"):
        build_correction_function(_std_set(DCM=swap))


def test_self_absorption_warns():
    def absorbing(m):
        a = m.absorption
        extra = 0.06 * np.exp(-0.5 * ((a.sample.wavelength - 520) / 15) ** 2)  # inside C153's emission
        return replace(m, absorption=Absorption(Spectrum(a.sample.wavelength, a.sample.intensity + extra),
                                                a.blank))
    cfx = build_correction_function(_std_set(coumarin153=absorbing))
    assert any("self-absorption" in w.message and w.subject == "coumarin153" for w in cfx.report.warnings)


def test_manifest_requires_absorption(dataset):
    doc = yaml.safe_load(dataset.read_text())
    del doc["standards"]["TPB"]["absorption"]
    p = dataset.parent / "no_abs.yaml"
    p.write_text(yaml.safe_dump(doc))
    with pytest.raises(fluorcal.MissingAbsorptionError):
        load_manifest(p)
    doc = yaml.safe_load(dataset.read_text())
    del doc["standards"]["TPB"]["absorption"]["blank"]
    p.write_text(yaml.safe_dump(doc))
    with pytest.raises(fluorcal.MissingAbsorptionError, match="absorption blank"):
        load_manifest(p)
    doc = yaml.safe_load(dataset.read_text())
    doc["standards"]["TPB"]["absorbance_at_excitation"] = 0.04
    p.write_text(yaml.safe_dump(doc))
    with pytest.raises(ValueError, match="no longer used"):
        load_manifest(p)


def test_apply_with_optional_absorption(dataset, cf, tmp_path):
    d = dataset.parent / "data"
    out = tmp_path / "u.csv"
    args = ["apply", "--cf", str(tmp_path / "cf.csv"), "--sample", str(d / "unknown_sample.csv"),
            "--blank", str(d / "unknown_blank_methanol.csv"), "--excitation", "400", "--crop", "-o", str(out),
            "--settings", str(dataset)]
    cf.save(tmp_path / "cf.csv")
    assert cli_main(args + ["--abs-sample", str(d / "unknown_absorption.csv")]) == 2  # solvent missing
    assert cli_main(args + ["--abs-sample", str(d / "unknown_absorption.csv"),
                            "--abs-blank", str(d / "unknown_absorption_blank_methanol.csv")]) == 0
    assert out.exists()


def test_excitation_bandpass_may_differ_between_standards():
    """Only the response-defining (emission-side) settings must be shared by all standards."""
    def narrower(m):
        s = {**m.sample_settings.values, "excitation_slit_nm": 1.0, "integration_time_s": 2.0, "n_scans": 3}
        return replace(m, sample_settings=AcquisitionSettings(s), blank_settings=AcquisitionSettings(dict(s)))
    cfx = build_correction_function(_std_set(TPB=narrower, LDS751=narrower))
    assert not any("excitation_slit_nm" in i.message or "integration_time" in i.message for i in cfx.report.issues)


# --------------------------------------------------------------------------- review 2
def test_saved_cf_keeps_n_standards(cf, tmp_path):
    cf.save(tmp_path / "cf.csv")
    back = fluorcal.CorrectionFunction.load(tmp_path / "cf.csv")
    assert np.array_equal(back.n_contributing, cf.n_contributing)
    assert back.n_contributing.max() == 3  # e.g. 556-570 nm: TPB, coumarin 153 and DCM


def test_input_mistakes_give_clear_errors(dataset, tmp_path):
    with pytest.raises(ValueError, match="grid_step_nm"):
        build_correction_function(load_manifest(dataset).measurements, grid_step_nm=0)
    with pytest.raises(ValueError, match="'n_scans' must be a number"):
        AcquisitionSettings({"n_scans": "two"})
    d = dataset.parent / "data"
    assert cli_main(["apply", "--cf", "x.csv", "--sample", str(d / "unknown_sample.csv"),
                     "--blank", str(d / "unknown_blank_methanol.csv"), "--excitation", "400",
                     "--setting", "n_scans"]) == 1


def test_manifest_records_resolved_paths(dataset):
    cal = load_manifest(dataset)
    assert set(cal.files) == set(STANDARD_ORDER)
    for paths in cal.files.values():
        assert set(paths) == {"sample", "blank", "abs_sample", "abs_blank"}
        assert all(p.is_file() for p in paths.values())


# --------------------------------------------------------------------------- spectral representation
def test_to_tdm_is_lambda_to_the_fifth():
    rng = np.random.default_rng(3)
    wl = np.linspace(400, 800, 201)
    i = rng.uniform(0.1, 1.0, wl.size)
    nu, tdm = fluorcal.to_tdm(wl, i)
    ref = (i * wl**5)[::-1]
    assert np.all(np.diff(nu) > 0)
    np.testing.assert_allclose(tdm, ref / ref.max(), rtol=1e-12)


def test_to_tdm_inverts_the_pys3m_forward_model():
    # pyS3M models emission as a band g(ν̃) in the TDM representation and renders it as
    # I(λ) = g(ν̃)·ν̃³/λ²; to_tdm must recover g exactly.
    wl = np.linspace(500, 800, 301)
    nu = 1e7 / wl
    g = np.exp(-0.5 * ((nu - 16000) / 900) ** 2)
    nu_out, g_out = fluorcal.to_tdm(wl, g * nu**3 / wl**2)
    np.testing.assert_allclose(nu_out, nu[::-1])
    np.testing.assert_allclose(g_out, (g / g.max())[::-1], rtol=1e-10)


def test_representations_move_the_dcm_maximum():
    std = get_standard("DCM")
    wl, i = std.wavelength_nm, std.intensity
    naive = 1e7 / wl[np.argmax(i)]
    nu, inu = fluorcal.to_wavenumber(wl, i)
    nut, itdm = fluorcal.to_tdm(wl, i)
    per_cm, tdm = nu[np.argmax(inu)], nut[np.argmax(itdm)]
    assert naive > per_cm > tdm                 # each step moves the peak to the red
    assert naive - tdm == pytest.approx(345, abs=5)   # the value quoted in the docs


def test_absorption_to_tdm_divides_by_wavenumber_only():
    wl = np.array([300.0, 400.0, 500.0])
    eps = np.array([1.0, 2.0, 3.0])
    nu, a = fluorcal.absorption_to_tdm(wl, eps, normalise=False)
    np.testing.assert_allclose(nu, 1e7 / wl[::-1])
    np.testing.assert_allclose(a, (eps / (1e7 / wl))[::-1])


def test_corrected_csv_columns_are_consistent(tmp_path, corrected):
    import csv

    out = tmp_path / "corr.csv"
    corrected.save(out)
    rows = list(csv.DictReader(line for line in out.read_text().splitlines() if not line.startswith("#")))
    col = {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}
    nu, per_cm, tdm = col["wavenumber_cm-1"], col["technical_spectrum_per_cm-1_normalised"], \
        col["technical_spectrum_tdm_normalised"]
    np.testing.assert_allclose(nu, 1e7 / col["wavelength_nm"], rtol=1e-6)   # one point per row
    ok = per_cm > 0.05
    ratio = tdm[ok] / (per_cm[ok] / nu[ok] ** 3)
    np.testing.assert_allclose(ratio, ratio[0], rtol=1e-4)
    assert np.nanmax(tdm) == pytest.approx(1)


def test_read_measurement_needs_both_absorption_spectra(dataset):
    from fluorcal import MissingAbsorptionError

    d = dataset.parent / "data"
    args = (d / "unknown_sample.csv", d / "unknown_blank_methanol.csv", {**SETTINGS, "excitation_nm": 400})
    with pytest.raises(MissingAbsorptionError):
        read_measurement(*args, abs_sample=d / "unknown_absorption.csv")
    with pytest.raises(ValueError):
        read_measurement(*args, abs_blank=d / "unknown_absorption_blank_methanol.csv")
    m = read_measurement(*args, abs_sample=d / "unknown_absorption.csv",
                         abs_blank=d / "unknown_absorption_blank_methanol.csv")
    assert m.absorbance_at_excitation == pytest.approx(0.04, abs=0.005)
