"""Diagnostic figures. All functions draw into a supplied or new matplotlib Figure."""

from __future__ import annotations

from typing import Mapping

import numpy as np
from matplotlib.figure import Figure

from .correction import CorrectedSpectrum, CorrectionFunction, to_wavenumber
from .spectrum import Measurement
from .standards import STANDARD_ORDER, get_standard

__all__ = ["plot_raw", "plot_correction", "plot_corrected", "STANDARD_COLOURS"]

# Colour-blind-safe (Okabe-Ito), roughly ordered blue -> red like the emission.
STANDARD_COLOURS = {
    "tryptophan": "#7B3294",
    "alpha-NPO": "#0072B2",
    "TPB": "#56B4E9",
    "coumarin153": "#009E73",
    "DCM": "#E69F00",
    "LDS751": "#D55E00",
}


def _fig(fig, nrows, ncols=1, **kw):
    if fig is None:
        fig = Figure(figsize=(8, 2.6 * nrows), constrained_layout=True)
    else:
        fig.clear()
    axes = fig.subplots(nrows, ncols, sharex=True, **kw)
    return fig, np.atleast_1d(axes)


def plot_raw(measurements: Mapping[str, Measurement], fig: Figure | None = None) -> Figure:
    """Raw sample (solid) and blank (dashed) of each standard; the blank-subtracted
    spectrum compared with the standard's tabulated spectrum; and the solvent-subtracted
    absorption spectra."""
    fig, (ax1, ax2, ax3) = _fig(fig, 3)
    by_key = {get_standard(k).key: m for k, m in measurements.items()}
    for k in STANDARD_ORDER:
        if k not in by_key:
            continue
        m, c, std = by_key[k], STANDARD_COLOURS[k], get_standard(k)
        ax1.plot(m.sample.wavelength, m.sample.intensity, color=c, lw=1.2, label=std.display_name)
        ax1.plot(m.blank.wavelength, m.blank.intensity, color=c, lw=0.9, ls="--")
        try:
            net = m.net()
        except ValueError:
            continue
        inside = std.in_range(net.wavelength)
        peak = np.max(net.intensity[inside]) if inside.any() else np.max(net.intensity)
        ax2.plot(net.wavelength, net.intensity / peak, color=c, lw=1.2)
        ax2.plot(std.wavelength_nm, std.intensity, color=c, lw=0, marker="o", ms=2.5, alpha=0.6)
        if m.absorption is not None:
            try:
                a = m.absorption.net()
            except ValueError:
                continue
            ax3.plot(a.wavelength, a.intensity, color=c, lw=1.2)
            if m.absorbance_at_excitation is not None:
                ax3.plot(m.sample_settings.excitation_nm, m.absorbance_at_excitation, "o", color=c, ms=5)
    ax1.set_yscale("log", nonpositive="mask")
    ax1.set_ylabel("Raw signal")
    ax1.set_title("Measured spectra (solid) and solvent blanks (dashed)", fontsize=10, loc="left")
    lo_, hi_ = ax1.get_ylim()
    ax1.set_ylim(lo_, hi_ * 40)  # headroom for the legend
    ax1.legend(fontsize=8, ncol=6, frameon=False, loc="upper center")
    ax2.set_ylim(-0.05, 1.15)
    ax2.set_ylabel("Blank-subtracted, norm.")
    ax2.set_title("Uncorrected (lines) vs. standard spectra (dots): the difference is the "
                  "instrument response", fontsize=10, loc="left")
    ax3.axhspan(0.03, 0.05, color="0.85", lw=0, label="target A(λex) = 0.04 ± 0.01")
    ax3.axhline(0, color="k", lw=0.6)
    ax3.set_ylim(-0.01, 0.12)
    ax3.set_ylabel("Absorbance")
    ax3.set_title("Absorption (solution − solvent); dots: A at the excitation wavelength", fontsize=10, loc="left")
    ax3.legend(fontsize=8, frameon=False, loc="upper right")
    ax3.set_xlabel("Wavelength / nm")
    return fig


def plot_correction(cf: CorrectionFunction, fig: Figure | None = None) -> Figure:
    """The spliced correction function with each standard's contribution, the
    per-standard residuals, and the statistical uncertainty."""
    fig, (ax1, ax2, ax3) = _fig(fig, 3, gridspec_kw=dict(height_ratios=[2.2, 1.2, 1]))
    worst = 0.0
    for f in cf.factors:
        c = STANDARD_COLOURS[f.key]
        ax1.plot(f.wavelength, f.scaled, color=c, lw=0, marker="o", ms=2, alpha=0.7,
                 label=get_standard(f.key).display_name)
        resid = 100 * (f.scaled / cf(f.wavelength) - 1)
        ax2.plot(f.wavelength, resid, color=c, lw=1)
        worst = max(worst, float(np.nanpercentile(np.abs(resid), 99)))
    ax1.plot(cf.wavelength, cf.cf, color="k", lw=1.4, label="Correction function")
    ax1.fill_between(cf.wavelength, cf.cf - 2 * cf.sigma, cf.cf + 2 * cf.sigma, color="k", alpha=0.15, lw=0)
    ax1.set_yscale("log")
    ax1.set_ylabel("CF(λ)  (log)")
    ax1.set_title("Correction function: technical spectrum = (sample − blank) × CF", fontsize=10, loc="left")
    ax1.legend(fontsize=8, ncol=4, frameon=False)
    ax2.axhline(0, color="k", lw=0.7)
    for y in (-5, 5):
        ax2.axhline(y, color="0.6", lw=0.6, ls=":")
    ax2.set_ylabel("β·CFᵢ / CF − 1  (%)")
    ax2.set_title("Agreement of the standards with the spliced result (want ≲ ±3% in overlaps)",
                  fontsize=10, loc="left")
    lim = max(6.0, min(30.0, 1.3 * worst))  # always show +/-5 %, never more than +/-30 %
    ax2.set_ylim(-lim, lim)
    ax3.plot(cf.wavelength, 100 * cf.sigma / cf.cf, color="k", lw=1)
    ax3.set_ylabel("σ(CF)/CF  (%)")
    ax3.set_xlabel("Emission wavelength / nm")
    ax3.set_title("Statistical (noise) uncertainty only", fontsize=10, loc="left")
    return fig


def plot_corrected(result: CorrectedSpectrum, fig: Figure | None = None, wavenumber: bool = False) -> Figure:
    """Uncorrected vs. corrected spectrum (both normalised)."""
    fig, (ax,) = _fig(fig, 1)
    u = result.uncorrected
    if wavenumber:
        x0, y0 = to_wavenumber(u.wavelength, u.intensity)
        x1, y1 = result.wavenumber()
        ax.set_xlabel("Wavenumber / cm⁻¹")
    else:
        x0, y0 = u.wavelength, u.intensity / np.nanmax(u.intensity)
        x1, y1 = result.wavelength, result.normalised()
        ax.set_xlabel("Emission wavelength / nm")
    ax.plot(x0, y0, color="0.5", lw=1, label="Blank-subtracted, uncorrected")
    ax.plot(x1, y1, color="#0072B2", lw=1.5, label="Technical (corrected)")
    ax.set_ylabel("Normalised intensity")
    ax.legend(frameon=False, fontsize=9)
    return fig
