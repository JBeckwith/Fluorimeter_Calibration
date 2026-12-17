"""Synthetic calibration data, for tests and for trying the software out.

``make_synthetic_dataset`` simulates a fluorimeter with a known, made-up spectral
response, "measures" each standard and its solvent blank (dark counts, solvent Raman
band, Poisson noise) and writes the files plus a ready-to-run manifest. Because the
true response is known, the recovered correction function can be checked against it.
These files are SIMULATED and must never be used to correct real data.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .standards import STANDARD_ORDER, get_standard

__all__ = ["true_response", "standard_lineshape", "simulate_measurement", "simulate_absorption",
           "make_synthetic_dataset"]

# Scan ranges: the Table III range +/- a margin, starting clear of the excitation line.
SCAN_RANGES = {
    "tryptophan": (280, 470),
    "alpha-NPO": (330, 540),
    "TPB": (360, 620),
    "coumarin153": (440, 720),
    "DCM": (510, 790),
    "LDS751": (590, 860),
}


def true_response(wl) -> np.ndarray:
    """A made-up but realistic responsivity: PMT + grating roll-off with a polarisation
    (Wood's anomaly) feature near 660 nm and a smaller dip near 440 nm."""
    wl = np.asarray(wl, dtype=float)
    blue = 1 / (1 + np.exp(-(wl - 300) / 18))
    red = 1 / (1 + np.exp((wl - 760) / 35))
    r = blue * red * (1 + 0.15 * np.exp(-0.5 * ((wl - 660) / 12) ** 2)
                      - 0.08 * np.exp(-0.5 * ((wl - 440) / 15) ** 2)) * (0.6 + 0.4 * np.exp(-((wl - 420) / 250) ** 2))
    return r / r.max()


def standard_lineshape(key: str, wl) -> np.ndarray:
    """Table III spectrum with smooth exponential tails beyond the tabulated range."""
    std = get_standard(key)
    wl = np.asarray(wl, dtype=float)
    out = std(wl)
    lo, hi = std.useful_range_nm
    i0, i1 = std.intensity[0], std.intensity[-1]
    out = np.where(wl < lo, i0 * np.exp(-(lo - wl) / 9.0), out)
    out = np.where(wl > hi, i1 * np.exp(-(wl - hi) / 25.0), out)
    return out


def simulate_measurement(key: str, rng: np.random.Generator, step: float = 1.0,
                         peak_cps: float = 8e5, integration_time_s: float = 0.5,
                         dark_cps: float = 50.0, response=true_response):
    """Return ``(wavelength, sample_cps, blank_cps)`` for one standard."""
    std = get_standard(key)
    lo, hi = SCAN_RANGES[key]
    wl = np.arange(lo, hi + step / 2, step, dtype=float)
    lr = std.expected_raman_nm()
    raman = 3e3 * np.exp(-0.5 * ((wl - lr) / 2.5) ** 2) * response(wl)
    fl = standard_lineshape(key, wl) * response(wl)
    fl *= peak_cps / np.max(fl)
    blank_true = dark_cps + raman
    sample_true = dark_cps + 0.95 * raman + fl   # slight inner-filter loss of the Raman band
    t = integration_time_s
    sample = rng.poisson(sample_true * t) / t
    blank = rng.poisson(blank_true * t) / t
    return wl, sample, blank


# Made-up absorption band centres (nm) for the simulation; NOT literature values.
ABSORPTION_PEAKS = {"tryptophan": 280, "alpha-NPO": 330, "TPB": 345,
                    "coumarin153": 422, "DCM": 470, "LDS751": 560}
ABSORPTION_RANGE = (240.0, 860.0)


def simulate_absorption(key: str, rng: np.random.Generator, absorbance_at_excitation: float = 0.04,
                        step: float = 1.0):
    """Return ``(wavelength, solution_A, solvent_A)``: a Gaussian (in wavenumber) band scaled
    to the requested absorbance at the standard's excitation wavelength, on top of a small
    solvent/cuvette baseline shared by both spectra, plus photometric noise."""
    std = get_standard(key)
    wl = np.arange(ABSORPTION_RANGE[0], ABSORPTION_RANGE[1] + step / 2, step)
    nu, nu0 = 1e7 / wl, 1e7 / ABSORPTION_PEAKS[key]
    band = np.exp(-0.5 * ((nu - nu0) / 1500.0) ** 2)
    band *= absorbance_at_excitation / np.interp(std.excitation_nm, wl, band)
    baseline = 0.002 + 0.01 * np.exp(-(wl - 240) / 15)  # cuvette + solvent, rising into the UV
    solvent = baseline + rng.normal(0, 3e-4, wl.size)
    solution = baseline + band + rng.normal(0, 3e-4, wl.size)
    return wl, solution, solvent


def _write_four(outdir: Path, stem: str, solvent: str, what: str, fluorescence, absorption) -> list[str]:
    """Write the four files of one solution: fluorescence of the solution and of the solvent
    blank, absorption of both. Returns their paths relative to ``outdir``."""
    from .io import write_spectrum

    (wl, s, b), (wa, a_sol, a_blank) = fluorescence, absorption
    names = [f"data/{stem}_sample.csv", f"data/{stem}_blank_{solvent}.csv",
             f"data/{stem}_absorption.csv", f"data/{stem}_absorption_blank_{solvent}.csv"]
    files = [(wl, "intensity_cps", s, f"SIMULATED fluorescence of {what}"),
             (wl, "intensity_cps", b, f"SIMULATED {solvent} blank (same settings)"),
             (wa, "absorbance", a_sol, f"SIMULATED absorption of {what}"),
             (wa, "absorbance", a_blank, f"SIMULATED absorption of {solvent} (same cuvette)")]
    for name, (x, column, y, header) in zip(names, files):
        write_spectrum(outdir / name, {"wavelength_nm": x, column: y}, [header])
    return names


def make_synthetic_dataset(outdir: str | Path, seed: int = 1) -> Path:
    """Write a complete simulated calibration (6 x [fluorescence, fluorescence blank,
    absorption, absorption blank] + manifest). Returns the manifest path."""
    outdir = Path(outdir)
    (outdir / "data").mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    lines = [
        "# SIMULATED calibration data generated by fluorcal.synthetic - NOT REAL MEASUREMENTS.",
        "instrument: Simulated fluorimeter (fluorcal.synthetic.true_response)",
        "operator: fluorcal demo",
        "date: ''",
        "notes: Simulated data for trying the software; never use it to correct real spectra.",
        "loader: {wavelength_column: 0, intensity_column: 1, delimiter: auto}",
        "common_settings:",
        "  excitation_slit_nm: 2.0",
        "  emission_slit_nm: 2.0",
        "  integration_time_s: 0.5",
        "  n_scans: 1",
        "  intensity_units: cps",
        "  signal_mode: S1/R1",
        "  instrument_emission_correction: 'off'",
        "  excitation_polariser: none",
        "  emission_polariser: none",
        "  temperature_C: 23",
        "standards:",
    ]
    for k in STANDARD_ORDER:
        std = get_standard(k)
        fluorescence = simulate_measurement(k, rng)
        sf, bf, af, abf = _write_four(outdir, k, std.solvent,
                                      f"{std.full_name} in {std.solvent}, ex {std.excitation_nm:g} nm",
                                      fluorescence, simulate_absorption(k, rng))
        lines += [
            f"  {k}:",
            f"    settings: {{excitation_nm: {std.excitation_nm:g}}}   # sample AND blank",
            f"    sample: {sf}",
            f"    blank: {bf}",
            "    absorption:",
            f"      sample: {af}",
            f"      blank: {abf}",
        ]
    lines += ["options:", "  noise_model: poisson", "  normalise: min", ""]
    manifest = outdir / "calibration.yaml"
    manifest.write_text("\n".join(lines))

    # A test "unknown" sample: coumarin 153 again, to correct with the result.
    fluorescence = simulate_measurement("coumarin153", rng, peak_cps=4e5)
    _write_four(outdir, "unknown", "methanol", "the test sample (coumarin 153 in methanol), ex 400 nm",
                fluorescence, simulate_absorption("coumarin153", rng))
    return manifest
