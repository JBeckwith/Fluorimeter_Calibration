"""Building an emission correction function from the six standards, and applying it.

Implements the procedure of Gardecki & Maroncelli, Appl. Spectrosc. 52, 1179 (1998):

* Eq. 4  – per-standard correction factors ``CF_i(λ) = F_i(λ) / J_i(λ)`` where ``F_i`` is
  the standard (Table III) spectrum and ``J_i`` the blank-subtracted measured spectrum;
* Eqs. 7–8 – relative scale ``α_j`` between adjacent standards, the weighted mean of
  ``CF_{j-1}/CF_j`` over their overlap;
* Eq. 9  – cumulative scale ``β_i = Π_{k≤i} α_k`` (``α_1 = 1``);
* Eqs. 10–11 – the final correction function, the inverse-variance weighted mean of
  the scaled ``β_i CF_i``.

The correction function is *multiplicative*: technical spectrum = J(λ) × CF(λ).

Differences from the paper (all are generalisations; with Poisson counts and no
blank they reduce to the paper's equations):

* The variance of ``J_i`` is ``(sample + blank)`` counts rather than ``J_i`` alone,
  because subtracting the blank adds its noise.
* Intensities are converted to counts with the integration time and number of scans
  when they are known (``noise_model="poisson"``); otherwise, or with
  ``noise_model="empirical"``, the noise is estimated from the scatter of the data
  about a local smooth fit.
* Standards may be measured on different wavelength grids; every ``CF_i`` is
  interpolated onto one common output grid.
"""

from __future__ import annotations

import datetime as _dt
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Mapping

import numpy as np

from . import __version__
from .io import read_correction_function, write_spectrum
from .spectrum import RESPONSE_DEFINING_FIELDS, Measurement, Spectrum
from .standards import get_standard, in_splice_order
from .validation import (
    CalibrationError,
    Severity,
    ValidationReport,
    check_settings_compatible,
    validate_measurement,
    validate_standard_set,
)

__all__ = [
    "StandardFactor",
    "OverlapResult",
    "CorrectionFunction",
    "build_correction_function",
    "apply_correction",
    "CorrectedSpectrum",
    "to_wavenumber",
    "to_tdm",
    "absorption_to_tdm",
]

NOISE_MODELS = ("poisson", "empirical")


def _log_interp(x_new, x, y) -> np.ndarray:
    """Interpolate a positive function linearly in log(y); NaN outside ``x``."""
    return np.exp(np.interp(np.asarray(x_new, dtype=float), x, np.log(y), left=np.nan, right=np.nan))


def _savgol(y: np.ndarray, window: int, order: int) -> np.ndarray:
    from scipy.signal import savgol_filter  # deferred: scipy.signal is slow to import

    return savgol_filter(y, window, order)


def _odd_window(points: int, n: int) -> int:
    """``points`` rounded up to odd, and no longer than ``n`` data points."""
    return min(points | 1, n if n % 2 else n - 1)


# ---------------------------------------------------------------------------------------
# Noise
# ---------------------------------------------------------------------------------------

def _empirical_variance(y: np.ndarray, window: int = 11) -> np.ndarray:
    """Local noise variance from the residuals about a Savitzky-Golay fit."""
    w = _odd_window(window, y.size)
    if w < 5:
        return np.full(y.size, np.var(np.diff(y)) / 2 + 1e-30)
    order = 3 if w > 5 else 2
    resid = y - _savgol(y, w, order)
    # The fit absorbs part of the noise: E[resid^2] = sigma^2 (1 - h0), h0 = central weight.
    h0 = _savgol(np.eye(w)[w // 2], w, order)[w // 2]
    r2 = resid**2 / max(1 - h0, 0.05)
    k = max(2 * w + 1, 21)  # odd running-mean window
    var = np.convolve(np.pad(r2, k // 2, mode="reflect"), np.ones(k) / k, mode="valid")
    return np.maximum(var, max(np.median(var) * 1e-3, 1e-30))


def _variance_of_net(m: Measurement, noise_model: str) -> tuple[np.ndarray, str]:
    """Variance (in intensity units²) of the blank-subtracted spectrum."""
    s, b = m.sample.intensity, m.blank.intensity
    if noise_model == "empirical":
        return _empirical_variance(s) + _empirical_variance(b), "empirical (local scatter)"
    k = m.sample_settings.counts_per_unit()
    if k is None:
        # No conversion known: treat the values as counts (exactly the paper's assumption).
        return np.maximum(s + b, 1e-12), "Poisson, values treated as counts"
    # var(counts) = counts and intensity = counts / k, so var(I) = (S + B) / k.
    return np.maximum(s + b, 1e-12) / k, f"Poisson, {k:g} counts per unit"


# ---------------------------------------------------------------------------------------
# Results
# ---------------------------------------------------------------------------------------

@dataclass
class StandardFactor:
    """Correction factors from one standard (Eq. 4), on the common output grid."""

    key: str
    wavelength: np.ndarray       # points of the common grid where this standard is defined
    cf: np.ndarray               # unscaled CF_i
    rel_var: np.ndarray          # relative variance of CF_i  (= var(J)/J^2)
    beta: float = 1.0            # cumulative scale, Eq. 9
    alpha: float = 1.0           # scale relative to the previous standard, Eq. 7
    noise_description: str = ""

    @property
    def scaled(self) -> np.ndarray:
        return self.beta * self.cf


@dataclass
class OverlapResult:
    """Diagnostics of the splice between two adjacent standards."""

    lower: str
    upper: str
    wavelength: np.ndarray
    ratio: np.ndarray            # CF_lower / CF_upper over the overlap
    alpha: float                 # weighted mean of ratio (Eq. 7)
    alpha_sigma: float           # its standard error
    reduced_chi2: float          # scatter of ratio about alpha relative to its error bars
    max_deviation: float         # max |ratio/alpha - 1|
    slope_per_100nm: float       # fractional change of ratio across the overlap

    def describe(self) -> str:
        return (f"{self.lower} -> {self.upper}: alpha = {self.alpha:.4g} +/- {self.alpha_sigma:.2g} "
                f"over {self.wavelength[0]:g}-{self.wavelength[-1]:g} nm; ratio varies by up to "
                f"{100 * self.max_deviation:.1f}% (trend {100 * self.slope_per_100nm:+.1f}% per 100 nm), "
                f"reduced chi^2 = {self.reduced_chi2:.2g}")


@dataclass
class CorrectionFunction:
    """A spliced emission correction function: technical spectrum = J(λ) × CF(λ)."""

    wavelength: np.ndarray
    cf: np.ndarray
    sigma: np.ndarray                         # 1-sigma statistical uncertainty of cf
    n_contributing: np.ndarray                # number of standards at each wavelength
    factors: list[StandardFactor] = field(default_factory=list)
    overlaps: list[OverlapResult] = field(default_factory=list)
    report: ValidationReport = field(default_factory=ValidationReport)
    settings: dict = field(default_factory=dict)   # response-defining settings used
    metadata: dict = field(default_factory=dict)

    def __call__(self, wavelength_nm) -> np.ndarray:
        """CF interpolated (linearly in log CF) at ``wavelength_nm``; NaN outside its range."""
        return _log_interp(wavelength_nm, self.wavelength, self.cf)

    def relative_sigma(self, wavelength_nm) -> np.ndarray:
        wl = np.asarray(wavelength_nm, dtype=float)
        return np.interp(wl, self.wavelength, self.sigma / self.cf, left=np.nan, right=np.nan)

    @property
    def range(self) -> tuple[float, float]:
        return float(self.wavelength[0]), float(self.wavelength[-1])

    @property
    def response(self) -> np.ndarray:
        """Relative spectral responsivity R(λ) ∝ 1/CF, normalised to a maximum of 1."""
        r = 1.0 / self.cf
        return r / np.max(r)

    def summary(self) -> str:
        rel = self.sigma / self.cf
        lines = [f"Correction function {self.range[0]:g}-{self.range[1]:g} nm, "
                 f"{self.wavelength.size} points; CF spans a factor "
                 f"{np.max(self.cf) / np.min(self.cf):.2f}.",
                 f"Statistical uncertainty: median {100 * np.median(rel):.2f}%, "
                 f"max {100 * np.max(rel):.2f}% (at {self.wavelength[np.argmax(rel)]:g} nm)."]
        lines += ["  " + o.describe() for o in self.overlaps]
        lines.append("Note: the standard spectra themselves are accurate to a few % "
                     "(paper: <10% overall, better near band centres); that systematic error "
                     "is not included in the uncertainty column.")
        return "\n".join(lines)

    # -- persistence -----------------------------------------------------------------
    def save(self, path) -> None:
        """Write a CSV that :meth:`load` reads back."""
        header = [
            "Fluorimeter emission correction function (fluorcal "
            f"{self.metadata.get('fluorcal_version', __version__)})",
            "Method: Gardecki & Maroncelli, Appl. Spectrosc. 52, 1179 (1998)",
            "Usage: technical_spectrum = (sample - blank) * correction_factor",
            f"created: {self.metadata.get('created', '')}",
            f"instrument: {self.metadata.get('instrument', '')}",
            f"normalisation: {self.metadata.get('normalisation', '')}",
        ] + [f"setting.{k}: {v}" for k, v in sorted(self.settings.items())]
        write_spectrum(path, {"wavelength_nm": self.wavelength, "correction_factor": self.cf,
                              "uncertainty": self.sigma,
                              "n_standards": self.n_contributing.astype(float)}, header)

    @classmethod
    def load(cls, path) -> "CorrectionFunction":
        wl, cf, sigma, n, meta = read_correction_function(path)
        settings = {k.split(".", 1)[1]: v for k, v in meta.items() if k.startswith("setting.")}
        sigma = np.zeros_like(cf) if sigma is None else np.nan_to_num(sigma)
        n = np.ones_like(cf) if n is None else np.nan_to_num(n, nan=1.0)
        good = np.isfinite(cf) & (cf > 0)
        return cls(wavelength=wl[good], cf=cf[good], sigma=sigma[good], n_contributing=n[good],
                   settings=settings, metadata={**meta, "source": str(path)})

    def save_results(self, folder, figures: Mapping[str, object] | None = None, **report_extra) -> Path:
        """Write ``correction_function.csv``, ``calibration_report.json`` (with
        ``report_extra`` added) and ``figures`` (file name -> matplotlib Figure) to
        ``folder``, which is created if needed. Returns the folder."""
        out = Path(folder)
        out.mkdir(parents=True, exist_ok=True)
        self.save(out / "correction_function.csv")
        report = {**self.report_dict(), **report_extra}
        (out / "calibration_report.json").write_text(json.dumps(report, indent=2, default=str))
        for name, fig in (figures or {}).items():
            fig.savefig(out / name, dpi=150)
        return out

    def report_dict(self) -> dict:
        def span(wl):
            return [float(wl[0]), float(wl[-1])]

        return dict(
            metadata=self.metadata,
            settings=self.settings,
            range_nm=list(self.range),
            standards=[dict(key=f.key, alpha=f.alpha, beta=f.beta, range_nm=span(f.wavelength),
                            noise=f.noise_description) for f in self.factors],
            overlaps=[dict(lower=o.lower, upper=o.upper, alpha=o.alpha, alpha_sigma=o.alpha_sigma,
                           reduced_chi2=o.reduced_chi2, max_deviation=o.max_deviation,
                           slope_per_100nm=o.slope_per_100nm, range_nm=span(o.wavelength))
                      for o in self.overlaps],
            validation=self.report.to_list(),
        )


# ---------------------------------------------------------------------------------------
# Building: one function per step of the paper's procedure
# ---------------------------------------------------------------------------------------

def _check_options(noise_model, normalise, smooth_window_nm, grid_step_nm) -> None:
    if noise_model not in NOISE_MODELS:
        raise ValueError(f"noise_model must be one of {NOISE_MODELS}, not {noise_model!r}")
    if normalise not in ("min", "max", None):
        try:
            float(normalise)
        except (TypeError, ValueError):
            raise ValueError(f"normalise must be 'min', 'max', a wavelength in nm, or None; "
                             f"not {normalise!r}") from None
    if smooth_window_nm is not None and float(smooth_window_nm) < 0:
        raise ValueError("smooth_window_nm must be positive")
    if grid_step_nm is not None and not float(grid_step_nm) > 0:
        raise ValueError(f"grid_step_nm must be > 0, not {grid_step_nm!r}")


def _factor_native(key: str, m: Measurement, noise_model: str):
    """Eq. 4 on the measured grid, restricted to the standard's Table III range."""
    std = get_standard(key)
    net = m.net()
    var, description = _variance_of_net(m, noise_model)
    inside = std.in_range(net.wavelength)
    wl, J = net.wavelength[inside], net.intensity[inside]
    return wl, std(wl) / J, var[inside] / J**2, description


def _common_grid(native: list[tuple], step: float | None) -> np.ndarray:
    """Output grid spanning every standard, at ``step`` (default: the finest measured step)."""
    if step is None:
        step = float(np.round(min(np.median(np.diff(wl)) for wl, *_ in native), 3))
    lo = min(wl[0] for wl, *_ in native)
    hi = max(wl[-1] for wl, *_ in native)
    start = np.ceil(lo / step - 1e-9) * step
    return np.round(np.arange(start, hi + step * 1e-6, step), 6)


def _on_grid(key, native, grid) -> StandardFactor:
    wl, cf, rel_var, description = native
    g = grid[(grid >= wl[0] - 1e-9) & (grid <= wl[-1] + 1e-9)]
    return StandardFactor(key, g, _log_interp(g, wl, cf), np.interp(g, wl, rel_var),
                          noise_description=description)


def _weighted_ratio(r: np.ndarray, var: np.ndarray, wl: np.ndarray):
    """Eq. 7: inverse-variance mean of ``r``, with diagnostics of how constant ``r`` is."""
    w = 1.0 / var
    alpha = float(np.sum(w * r) / np.sum(w))
    chi2 = float(np.sum(w * (r - alpha) ** 2) / max(r.size - 1, 1))
    # Inflate the error if the scatter exceeds the error bars (Birge ratio).
    alpha_sigma = float(np.sqrt(1.0 / np.sum(w)) * np.sqrt(max(chi2, 1.0)))
    max_dev = float(np.max(np.abs(r / alpha - 1)))
    slope = float(np.polyfit(wl - wl.mean(), r / alpha, 1, w=np.sqrt(w))[0] * 100) if r.size >= 3 else 0.0
    return alpha, alpha_sigma, chi2, max_dev, slope


def _splice(factors: list[StandardFactor], report: ValidationReport, overlap_warn: float) -> list[OverlapResult]:
    """Eqs. 7-9: set ``alpha`` and ``beta`` of each factor, blue to red."""
    overlaps = []
    for a, b in zip(factors, factors[1:]):
        common, ia, ib = np.intersect1d(a.wavelength, b.wavelength, return_indices=True)
        if common.size < 3:  # validation should have caught this
            report.add(Severity.ERROR, f"{a.key}/{b.key} overlap",
                       f"Only {common.size} common wavelengths; the standards cannot be spliced.")
            raise CalibrationError(report)
        r = a.cf[ia] / b.cf[ib]
        var = r**2 * (a.rel_var[ia] + b.rel_var[ib])                                    # Eq. 8
        alpha, alpha_sigma, chi2, max_dev, slope = _weighted_ratio(r, var, common)       # Eq. 7
        b.alpha, b.beta = alpha, a.beta * alpha                                          # Eq. 9
        overlaps.append(OverlapResult(a.key, b.key, common, r, alpha, alpha_sigma, chi2, max_dev, slope))
        if max_dev > overlap_warn:
            report.add(Severity.WARNING, f"{a.key}/{b.key} overlap",
                       f"The two standards disagree on the shape of the response by up to "
                       f"{100 * max_dev:.1f}% within their overlap ({common[0]:g}-{common[-1]:g} nm; "
                       f"trend {100 * slope:+.1f}% per 100 nm). Typical causes: wrong or "
                       "mismatched blank, inner-filter effect (OD too high), wrong excitation "
                       "wavelength, contaminated or degraded standard, or detector non-linearity.")
    return overlaps


def _weighted_mean(grid: np.ndarray, factors: list[StandardFactor]):
    """Eqs. 10-11: inverse-variance mean of the scaled factors at every grid point."""
    num, den, count = np.zeros_like(grid), np.zeros_like(grid), np.zeros_like(grid)
    for f in factors:
        idx = np.searchsorted(grid, f.wavelength - 1e-9)
        var = f.scaled**2 * f.rel_var                                                    # Eq. 11
        num[idx] += f.scaled / var
        den[idx] += 1.0 / var
        count[idx] += 1
    keep = den > 0
    return grid[keep], num[keep] / den[keep], 1.0 / np.sqrt(den[keep]), count[keep]     # Eq. 10


def _smooth(grid, cf, window_nm, report) -> np.ndarray:
    step = float(np.median(np.diff(grid)))
    w = _odd_window(int(round(window_nm / step)), grid.size)
    if w < 5:
        report.add(Severity.INFO, "correction function",
                   f"Smoothing window {window_nm:g} nm is under 5 points; not smoothed.")
        return cf
    report.add(Severity.INFO, "correction function",
               f"Smoothed with a {w}-point ({w * step:g} nm) Savitzky-Golay filter.")
    return np.exp(_savgol(np.log(cf), w, 2))


def _normalisation(grid, cf, normalise) -> float:
    if normalise == "min":
        return float(np.min(cf))
    if normalise == "max":
        return float(np.max(cf))
    if normalise is None:
        return 1.0
    at = float(normalise)
    if not grid[0] <= at <= grid[-1]:
        raise ValueError(f"Cannot normalise at {at:g} nm: outside the correction function's "
                         f"range {grid[0]:g}-{grid[-1]:g} nm.")
    return float(_log_interp(at, grid, cf))


def _file_names(m: Measurement) -> dict:
    names = dict(sample=m.sample.source, blank=m.blank.source)
    if m.absorption is not None:
        names.update(absorption_sample=m.absorption.sample.source,
                     absorption_blank=m.absorption.blank.source)
    return names


def build_correction_function(
    measurements: Mapping[str, Measurement],
    *,
    require_all: bool = True,
    noise_model: str = "poisson",
    grid_step_nm: float | None = None,
    normalise: str | float | None = "min",
    smooth_window_nm: float | None = None,
    max_linear_signal: float | None = None,
    overlap_warn: float = 0.05,
    instrument: str = "",
) -> CorrectionFunction:
    """Build an emission correction function from the standard measurements.

    Parameters
    ----------
    measurements
        ``{standard_name: Measurement}``; each Measurement holds the standard's spectrum
        **and its solvent blank**, with the settings used for each, **and the absorption
        spectra of the solution and of the solvent**.
    require_all
        Require all six standards (default). With False, a contiguous subset is accepted
        and the result only covers that subset's range.
    noise_model
        ``"poisson"`` (the paper's photon-counting weights) or ``"empirical"``.
    grid_step_nm
        Step of the output grid; default = the finest measured step.
    normalise
        ``"min"`` (CF = 1 where the instrument is most sensitive; default), ``"max"``,
        a wavelength in nm (CF = 1 there), or None.
    smooth_window_nm
        Optional Savitzky–Golay smoothing of the final CF (off by default, as in the paper).
    max_linear_signal
        Optional detector linearity limit (in the file's units) to warn about.
    overlap_warn
        Warn if, within an overlap, ``CF_{j-1}/CF_j`` deviates from its mean by more than
        this fraction (default 5 %).

    Raises
    ------
    CalibrationError
        If validation finds any error; ``exc.report`` lists every issue.
    """
    _check_options(noise_model, normalise, smooth_window_nm, grid_step_nm)
    report = validate_standard_set(measurements, require_all=require_all,
                                   max_linear_signal=max_linear_signal)
    if not report.ok:
        raise CalibrationError(report)

    by_key = in_splice_order(measurements)
    keys = list(by_key)

    native = [_factor_native(k, by_key[k], noise_model) for k in keys]                   # Eq. 4
    grid = _common_grid(native, grid_step_nm)
    factors = [_on_grid(k, n, grid) for k, n in zip(keys, native)]
    overlaps = _splice(factors, report, overlap_warn)                                    # Eqs. 7-9
    grid, cf, sigma, count = _weighted_mean(grid, factors)                               # Eqs. 10-11
    if smooth_window_nm:
        cf = _smooth(grid, cf, float(smooth_window_nm), report)

    norm = _normalisation(grid, cf, normalise)
    cf, sigma = cf / norm, sigma / norm
    for f in factors:
        f.beta /= norm

    # Response-defining settings (validation has checked they agree across standards).
    settings = {f: by_key[keys[0]].sample_settings.get(f) for f in RESPONSE_DEFINING_FIELDS
                if all(by_key[k].sample_settings.get(f) is not None for k in keys)}

    metadata = dict(fluorcal_version=__version__,
                    created=_dt.datetime.now().isoformat(timespec="seconds"),
                    instrument=instrument, noise_model=noise_model,
                    normalisation=str(normalise), standards=",".join(keys),
                    absorbance_at_excitation={k: by_key[k].absorbance_at_excitation for k in keys},
                    files={k: _file_names(by_key[k]) for k in keys})
    return CorrectionFunction(grid, cf, sigma, count, factors, overlaps, report, settings, metadata)


# ---------------------------------------------------------------------------------------
# Applying
# ---------------------------------------------------------------------------------------

@dataclass
class CorrectedSpectrum:
    """A technical (instrument-corrected) emission spectrum."""

    wavelength: np.ndarray
    intensity: np.ndarray        # technical spectrum, photons / nm (arbitrary scale)
    sigma: np.ndarray            # uncertainty from the correction function only
    uncorrected: Spectrum        # blank-subtracted, uncorrected
    report: ValidationReport

    def normalised(self) -> np.ndarray:
        return self.intensity / np.nanmax(self.intensity)

    def wavenumber(self):
        """``(wavenumber_cm1, intensity_per_cm1)``, intensity normalised to max 1."""
        return to_wavenumber(self.wavelength, self.intensity)

    def tdm(self):
        """``(wavenumber_cm1, I(ν̃)/ν̃³)``: transition-dipole-moment representation,
        normalised to max 1. See :func:`to_tdm`."""
        return to_tdm(self.wavelength, self.intensity)

    def save(self, path) -> None:
        nu, i_nu = self.wavenumber()
        _, i_tdm = self.tdm()
        write_spectrum(path, {
            "wavelength_nm": self.wavelength,
            "uncorrected_blank_subtracted": self.uncorrected.intensity,
            "technical_spectrum": self.intensity,
            "technical_spectrum_uncertainty": self.sigma,
            "technical_spectrum_normalised": self.normalised(),
            # Wavenumbers are in descending order here so that every row is one data point.
            "wavenumber_cm-1": nu[::-1],
            "technical_spectrum_per_cm-1_normalised": i_nu[::-1],
            "technical_spectrum_tdm_normalised": i_tdm[::-1],
        }, header=["Corrected with fluorcal (Gardecki & Maroncelli 1998 method)",
                   "technical_spectrum = (sample - blank) * CF; photons per nm, arbitrary scale",
                   "per_cm-1 column = I_lambda * lambda^2, i.e. photons per unit wavenumber",
                   "tdm column = per_cm-1 / wavenumber^3, transition-dipole-moment representation "
                   "(Angulo, Grampp & Rosspeintner, Spectrochim. Acta A 65, 727 (2006))"])


def _on_wavenumber_axis(wavelength_nm, values, normalise: bool):
    """``(ν̃, values)`` in ascending wavenumber order, optionally normalised to max 1."""
    nu = 1e7 / np.asarray(wavelength_nm, dtype=float)
    order = np.argsort(nu)
    y = np.asarray(values, dtype=float)[order]
    return nu[order], (y / np.nanmax(y) if normalise else y)


def to_wavenumber(wavelength_nm, intensity_per_nm, normalise: bool = True):
    """Convert a spectrum per unit wavelength into one per unit wavenumber.

    ``I(ν̃) = I(λ) λ² / 10⁷``: a 1 nm step spans 10⁷/λ² cm⁻¹ (ν̃ = 10⁷/λ), so photons
    per nm become photons per cm⁻¹ by multiplying by λ²/10⁷. Returned in ascending
    wavenumber order.
    """
    wl = np.asarray(wavelength_nm, dtype=float)
    return _on_wavenumber_axis(wl, np.asarray(intensity_per_nm, dtype=float) * wl**2 / 1e7, normalise)


def to_tdm(wavelength_nm, intensity_per_nm, normalise: bool = True):
    """Convert an emission spectrum per unit wavelength (photons per nm) into the
    transition-dipole-moment (TDM) representation, ``I(ν̃)/ν̃³``.

    The photon emission rate at ν̃ is proportional to ν̃³|M|², so dividing the spectrum
    per unit wavenumber, ``I(ν̃) = I(λ)·λ²/10⁷``, by ν̃³ leaves |M|² times the line shape
    (Angulo, Grampp & Rosspeintner, Spectrochim. Acta A 65, 727-731 (2006),
    doi:10.1016/j.saa.2006.01.007). Overall this is ``I(λ)·λ⁵`` up to a constant.
    The input must be in photons, not energy, per nm (the output of ``fluorcal`` is).
    Refractive-index factors are left out (constant for a given solvent).

    Returns ``(wavenumber_cm1, intensity_tdm)`` in ascending wavenumber order.
    """
    nu, i_nu = to_wavenumber(wavelength_nm, intensity_per_nm, normalise=False)
    i_tdm = i_nu / nu**3
    return nu, (i_tdm / np.nanmax(i_tdm) if normalise else i_tdm)


def absorption_to_tdm(wavelength_nm, absorption, normalise: bool = True):
    """Convert an absorption spectrum (ε or absorbance) into the TDM representation,
    ``ε(ν̃)/ν̃``.

    ε is a value at each wavelength, not an amount per nm, so no λ² factor applies: the
    values are only divided by ν̃ = 10⁷/λ (Angulo, Grampp & Rosspeintner 2006).

    Returns ``(wavenumber_cm1, absorption_tdm)`` in ascending wavenumber order.
    """
    wl = np.asarray(wavelength_nm, dtype=float)
    return _on_wavenumber_axis(wl, np.asarray(absorption, dtype=float) * wl / 1e7, normalise)


def apply_correction(measurement: Measurement, cf: CorrectionFunction, *,
                     crop: bool = False) -> CorrectedSpectrum:
    """Correct a fluorescence spectrum (which must come with its solvent blank).

    The blank is subtracted, then the result is multiplied by the correction function.
    With ``crop=False`` (default) any part of the spectrum outside the range of the
    correction function is an error; with ``crop=True`` it is dropped with a warning.

    Raises
    ------
    CalibrationError
        If validation finds any error; ``exc.report`` lists every issue.
    """
    subject = measurement.name or measurement.sample.label
    report = validate_measurement(measurement)
    report.extend(check_settings_compatible(cf.settings, measurement.sample_settings, subject))
    lo, hi = cf.range
    wl = measurement.sample.wavelength
    outside = (wl < lo - 1e-9) | (wl > hi + 1e-9)
    if outside.any():
        msg = (f"{outside.sum()} points ({wl[outside].min():g}-{wl[outside].max():g} nm) lie outside "
               f"the correction function's range {lo:g}-{hi:g} nm.")
        if crop:
            report.add(Severity.WARNING, subject, msg + " They were dropped.")
        else:
            report.add(Severity.ERROR, subject, msg + " Use crop=True to drop them; never "
                       "extrapolate a correction function.")
    if (~outside).sum() < 3:
        report.add(Severity.ERROR, subject,
                   f"Fewer than 3 points lie inside the correction function's range {lo:g}-{hi:g} nm.")
    if not report.ok:
        raise CalibrationError(report)

    net = measurement.net()
    w, j = net.wavelength[~outside], net.intensity[~outside]
    corrected = j * cf(w)
    sigma = np.abs(corrected) * cf.relative_sigma(w)
    return CorrectedSpectrum(w, corrected, sigma, Spectrum(w, j, source=net.source), report)
