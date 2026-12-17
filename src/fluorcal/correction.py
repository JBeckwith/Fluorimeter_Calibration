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
from dataclasses import dataclass, field
from typing import Mapping

import numpy as np
from scipy.signal import savgol_filter

from . import __version__
from .spectrum import AcquisitionSettings, Measurement, Spectrum
from .standards import STANDARD_ORDER, get_standard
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
]


# ---------------------------------------------------------------------------------------
# Noise
# ---------------------------------------------------------------------------------------

def _empirical_variance(y: np.ndarray, window: int = 11) -> np.ndarray:
    """Local noise variance from residuals about a Savitzky-Golay fit."""
    n = y.size
    w = min(window if window % 2 else window + 1, n if n % 2 else n - 1)
    if w < 5:
        return np.full(n, np.var(np.diff(y)) / 2 + 1e-30)
    order = 3 if w > 5 else 2
    resid = y - savgol_filter(y, w, order)
    # A SG fit absorbs part of the noise: correct with the central-coefficient leverage.
    h0 = savgol_filter(np.eye(w)[w // 2], w, order)[w // 2]
    r2 = resid**2 / max(1 - h0, 0.05)
    k = max(2 * w + 1, 21)
    kernel = np.ones(k) / k
    pad = np.pad(r2, k // 2, mode="reflect")
    var = np.convolve(pad, kernel, mode="valid")[:n]
    floor = max(np.median(var) * 1e-3, 1e-30)
    return np.maximum(var, floor)


def _variance_of_net(m: Measurement, noise_model: str) -> tuple[np.ndarray, str]:
    """Variance (in intensity units²) of the blank-subtracted spectrum."""
    s, b = m.sample.intensity, m.blank.intensity
    if noise_model == "poisson":
        k = m.sample_settings.counts_per_unit()
        if k is not None:
            # var(counts) = counts, intensity = counts / k  =>  var(I) = (S + B) / k
            return np.maximum(s + b, 1e-12) / k, f"Poisson, {k:g} counts per unit"
        # No conversion known: treat the values as counts (exactly the paper's assumption).
        return np.maximum(s + b, 1e-12), "Poisson, values treated as counts"
    if noise_model == "empirical":
        return _empirical_variance(s) + _empirical_variance(b), "empirical (local scatter)"
    raise ValueError(f"noise_model must be 'poisson' or 'empirical', not {noise_model!r}")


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
        wl = np.asarray(wavelength_nm, dtype=float)
        return np.exp(np.interp(wl, self.wavelength, np.log(self.cf), left=np.nan, right=np.nan))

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
        lines = [f"Correction function {self.range[0]:g}-{self.range[1]:g} nm, "
                 f"{self.wavelength.size} points; CF spans a factor "
                 f"{np.max(self.cf) / np.min(self.cf):.2f}."]
        rs = self.sigma / self.cf
        lines.append(f"Statistical uncertainty: median {100 * np.median(rs):.2f}%, "
                     f"max {100 * np.max(rs):.2f}% (at {self.wavelength[np.argmax(rs)]:g} nm).")
        lines += ["  " + o.describe() for o in self.overlaps]
        lines.append("Note: the standard spectra themselves are accurate to a few % "
                     "(paper: <10% overall, better near band centres); that systematic error "
                     "is not included in the uncertainty column.")
        return "\n".join(lines)

    # -- persistence -----------------------------------------------------------------
    def save(self, path) -> None:
        """Write a CSV that :func:`fluorcal.io.read_correction_function` reads back."""
        from .io import write_spectrum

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
        from .io import read_correction_function

        wl, cf, sig, meta = read_correction_function(path)
        settings = {k.split(".", 1)[1]: v for k, v in meta.items() if k.startswith("setting.")}
        if sig is None:
            sig = np.zeros_like(cf)
        good = np.isfinite(cf) & (cf > 0)
        return cls(wavelength=wl[good], cf=cf[good], sigma=np.nan_to_num(sig[good]),
                   n_contributing=np.ones(good.sum()), settings=settings,
                   metadata={**meta, "source": str(path)})

    def report_dict(self) -> dict:
        return dict(
            metadata=self.metadata,
            settings=self.settings,
            range_nm=list(self.range),
            standards=[dict(key=f.key, alpha=f.alpha, beta=f.beta,
                            range_nm=[float(f.wavelength[0]), float(f.wavelength[-1])],
                            noise=f.noise_description) for f in self.factors],
            overlaps=[dict(lower=o.lower, upper=o.upper, alpha=o.alpha, alpha_sigma=o.alpha_sigma,
                           reduced_chi2=o.reduced_chi2, max_deviation=o.max_deviation,
                           slope_per_100nm=o.slope_per_100nm,
                           range_nm=[float(o.wavelength[0]), float(o.wavelength[-1])])
                      for o in self.overlaps],
            validation=self.report.to_list(),
        )


# ---------------------------------------------------------------------------------------
# Building
# ---------------------------------------------------------------------------------------

def _common_grid(factors_native, step: float | None) -> np.ndarray:
    lo = min(w[0] for w, *_ in factors_native)
    hi = max(w[-1] for w, *_ in factors_native)
    if step is None:
        step = min(float(np.median(np.diff(w))) for w, *_ in factors_native)
        step = float(np.round(step, 3))
    start = np.ceil(lo / step - 1e-9) * step
    grid = np.arange(start, hi + step * 1e-6, step)
    return np.round(grid, 6)


def _weighted_ratio(r: np.ndarray, var: np.ndarray, wl: np.ndarray):
    w = 1.0 / var
    alpha = float(np.sum(w * r) / np.sum(w))
    alpha_sigma = float(np.sqrt(1.0 / np.sum(w)))
    dof = max(r.size - 1, 1)
    chi2 = float(np.sum(w * (r - alpha) ** 2) / dof)
    # Inflate the error if the scatter exceeds the error bars (Birge ratio).
    alpha_sigma *= np.sqrt(max(chi2, 1.0))
    dev = float(np.max(np.abs(r / alpha - 1)))
    if r.size >= 3 and wl[-1] > wl[0]:
        slope = float(np.polyfit(wl - wl.mean(), r / alpha, 1, w=np.sqrt(w))[0] * 100)
    else:
        slope = 0.0
    return alpha, alpha_sigma, chi2, dev, slope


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
    raise_on_error: bool = True,
) -> CorrectionFunction:
    """Build an emission correction function from the standard measurements.

    Parameters
    ----------
    measurements
        ``{standard_name: Measurement}``; each Measurement holds the standard's spectrum
        **and its solvent blank**, with the settings used for each.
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
    raise_on_error
        Raise :class:`CalibrationError` if validation finds errors (default). If False, an
        empty CorrectionFunction carrying the report is returned instead.
    """
    report = validate_standard_set(measurements, require_all=require_all,
                                   max_linear_signal=max_linear_signal)
    if not report.ok:
        if raise_on_error:
            raise CalibrationError(report)
        return CorrectionFunction(np.array([]), np.array([]), np.array([]), np.array([]), report=report)

    by_key = {get_standard(k).key: m for k, m in measurements.items()}
    keys = [k for k in STANDARD_ORDER if k in by_key]

    # Eq. 4 on each standard's native grid, restricted to the Table III range.
    native = []
    for k in keys:
        std, m = get_standard(k), by_key[k]
        net = m.net()
        var, desc = _variance_of_net(m, noise_model)
        lo, hi = std.useful_range_nm
        sel = (net.wavelength >= lo - 1e-9) & (net.wavelength <= hi + 1e-9)
        wl, J, vJ = net.wavelength[sel], net.intensity[sel], var[sel]
        cf = std(wl) / J
        native.append((wl, cf, vJ / J**2, desc))

    grid = _common_grid(native, grid_step_nm)
    factors: list[StandardFactor] = []
    for k, (wl, cf, rv, desc) in zip(keys, native):
        g = grid[(grid >= wl[0] - 1e-9) & (grid <= wl[-1] + 1e-9)]
        cf_g = np.exp(np.interp(g, wl, np.log(cf)))
        rv_g = np.interp(g, wl, rv)
        factors.append(StandardFactor(k, g, cf_g, rv_g, noise_description=desc))

    # Eqs. 7-9: splice adjacent standards.
    overlaps: list[OverlapResult] = []
    for i in range(1, len(factors)):
        a, b = factors[i - 1], factors[i]
        common = np.intersect1d(np.round(a.wavelength, 6), np.round(b.wavelength, 6))
        ia = np.searchsorted(np.round(a.wavelength, 6), common)
        ib = np.searchsorted(np.round(b.wavelength, 6), common)
        r = a.cf[ia] / b.cf[ib]
        var = r**2 * (a.rel_var[ia] + b.rel_var[ib])                        # Eq. 8
        alpha, asig, chi2, dev, slope = _weighted_ratio(r, var, common)       # Eq. 7
        b.alpha = alpha
        b.beta = a.beta * alpha                                              # Eq. 9
        ov = OverlapResult(a.key, b.key, common, r, alpha, asig, chi2, dev, slope)
        overlaps.append(ov)
        if dev > overlap_warn:
            report.add(Severity.WARNING, f"{a.key}/{b.key} overlap",
                       f"The two standards disagree on the shape of the response by up to "
                       f"{100 * dev:.1f}% within their overlap ({common[0]:g}-{common[-1]:g} nm; "
                       f"trend {100 * slope:+.1f}% per 100 nm). Typical causes: wrong or "
                       "mismatched blank, inner-filter effect (OD too high), wrong excitation "
                       "wavelength, contaminated or degraded standard, or detector non-linearity.")

    # Eqs. 10-11: inverse-variance weighted mean of beta_i * CF_i.
    num = np.zeros_like(grid)
    den = np.zeros_like(grid)
    count = np.zeros_like(grid)
    for f in factors:
        idx = np.searchsorted(grid, f.wavelength - 1e-9)
        s2 = f.scaled**2 * f.rel_var                                         # Eq. 11
        num[idx] += f.scaled / s2
        den[idx] += 1.0 / s2
        count[idx] += 1
    keep = den > 0
    grid, num, den, count = grid[keep], num[keep], den[keep], count[keep]
    cf = num / den                                                           # Eq. 10
    sigma = 1.0 / np.sqrt(den)

    if smooth_window_nm:
        step = float(np.median(np.diff(grid)))
        w = int(round(smooth_window_nm / step)) | 1
        if w >= 5:
            cf = np.exp(savgol_filter(np.log(cf), w, 2))
            report.add(Severity.INFO, "correction function",
                       f"Smoothed with a {w}-point ({w * step:g} nm) Savitzky-Golay filter.")

    if normalise == "min":
        norm = float(np.min(cf))
    elif normalise == "max":
        norm = float(np.max(cf))
    elif normalise is None:
        norm = 1.0
    else:
        norm = float(np.exp(np.interp(float(normalise), grid, np.log(cf))))
    cf, sigma = cf / norm, sigma / norm
    for f in factors:
        f.beta /= norm

    # Response-defining settings (identical across standards, checked by validation).
    from .spectrum import RESPONSE_DEFINING_FIELDS
    settings = {}
    for key in RESPONSE_DEFINING_FIELDS:
        vals = [by_key[k].sample_settings.get(key) for k in keys]
        if vals and all(v is not None for v in vals):
            settings[key] = vals[0]

    meta = dict(fluorcal_version=__version__,
                created=_dt.datetime.now().isoformat(timespec="seconds"),
                instrument=instrument, noise_model=noise_model,
                normalisation=str(normalise), standards=",".join(keys),
                files={k: dict(sample=by_key[k].sample.source, blank=by_key[k].blank.source) for k in keys})
    return CorrectionFunction(grid, cf, sigma, count, factors, overlaps, report, settings, meta)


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

    def save(self, path) -> None:
        from .io import write_spectrum

        nu, inu = self.wavenumber()
        write_spectrum(path, {
            "wavelength_nm": self.wavelength,
            "uncorrected_blank_subtracted": self.uncorrected.intensity,
            "technical_spectrum": self.intensity,
            "technical_spectrum_uncertainty": self.sigma,
            "technical_spectrum_normalised": self.normalised(),
            "wavenumber_cm-1": nu,
            "technical_spectrum_per_cm-1_normalised": inu,
        }, header=["Corrected with fluorcal (Gardecki & Maroncelli 1998 method)",
                   "technical_spectrum = (sample - blank) * CF; photons per nm, arbitrary scale",
                   "per_cm-1 column = I_lambda * lambda^2, i.e. photons per unit wavenumber"])


def to_wavenumber(wavelength_nm, intensity_per_nm, normalise: bool = True):
    """Convert a spectrum per unit wavelength into one per unit wavenumber.

    ``I(ν̃) = I(λ) λ² / 10⁷`` (Jacobian of λ → ν̃ = 10⁷/λ). Returned in ascending
    wavenumber order.
    """
    wl = np.asarray(wavelength_nm, dtype=float)
    inu = np.asarray(intensity_per_nm, dtype=float) * wl**2 / 1e7
    nu = 1e7 / wl
    order = np.argsort(nu)
    nu, inu = nu[order], inu[order]
    if normalise:
        inu = inu / np.nanmax(inu)
    return nu, inu


def apply_correction(measurement: Measurement, cf: CorrectionFunction, *,
                     crop: bool = False, raise_on_error: bool = True) -> CorrectedSpectrum:
    """Correct a fluorescence spectrum (which must come with its solvent blank).

    The blank is subtracted, then the result is multiplied by the correction function.
    With ``crop=False`` (default) any part of the spectrum outside the range of the
    correction function is an error; with ``crop=True`` it is dropped with a warning.
    """
    rep = validate_measurement(measurement)
    rep.extend(check_settings_compatible(cf.settings, measurement.sample_settings,
                                         measurement.name or measurement.sample.label))
    lo, hi = cf.range
    wl = measurement.sample.wavelength
    outside = (wl < lo - 1e-9) | (wl > hi + 1e-9)
    if outside.any():
        msg = (f"{outside.sum()} points ({wl[outside].min():g}-{wl[outside].max():g} nm) lie outside "
               f"the correction function's range {lo:g}-{hi:g} nm.")
        if crop:
            rep.add(Severity.WARNING, measurement.name or measurement.sample.label, msg + " They were dropped.")
        else:
            rep.add(Severity.ERROR, measurement.name or measurement.sample.label,
                    msg + " Use crop=True to drop them; never extrapolate a correction function.")
    if not rep.ok:
        if raise_on_error:
            raise CalibrationError(rep)
    net = measurement.net()
    keep = ~outside
    if keep.sum() < 3:
        raise CalibrationError(rep)
    w = net.wavelength[keep]
    c = cf(w)
    corr = net.intensity[keep] * c
    sig = np.abs(corr) * cf.relative_sigma(w)
    unc = Spectrum(w, net.intensity[keep], source=net.source)
    return CorrectedSpectrum(w, corr, sig, unc, rep)
