"""Make docs/figures/spectral_representation.png.

Shows one emission spectrum (DCM in methanol, Table III of Gardecki & Maroncelli 1998,
photons per nm) in three representations, all plotted against wavenumber:

1. I(λ) simply re-plotted against ν̃ = 10⁷/λ (wrong: the λ² factor is missing),
2. I(ν̃) = I(λ)·λ²                (photons per unit wavenumber),
3. I(ν̃)/ν̃³                       (transition-dipole-moment representation).

See Angulo, Grampp & Rosspeintner, Spectrochim. Acta A 65, 727-731 (2006).

Run:  python docs/figures/make_spectral_representation.py
Arial is used if installed, otherwise Helvetica or a metric-compatible clone (Nimbus Sans,
TeX Gyre Heros, Liberation Sans).
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager

import fluorcal

OUT = Path(__file__).with_name("spectral_representation.png")
_FONTS = ["Arial", "Helvetica", "Nimbus Sans", "TeX Gyre Heros", "Liberation Sans"]


def _set_font() -> str:
    installed = {f.name for f in font_manager.fontManager.ttflist}
    font = next((f for f in _FONTS if f in installed), "DejaVu Sans")
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": [font],
        # Maths (ν̃, superscripts) in the same typeface as the text.
        "mathtext.fontset": "custom",
        "mathtext.rm": font,
        "mathtext.it": f"{font}:italic",
        "mathtext.bf": f"{font}:bold",
        "font.size": 10,
    })
    return font


def _inv(x):
    """10⁴/x, for the secondary axis (10³ cm⁻¹ <-> nm); 1/0 -> inf without a warning."""
    with np.errstate(divide="ignore"):
        return 1e4 / np.asarray(x, dtype=float)


def main() -> None:
    font = _set_font()
    std = fluorcal.get_standard("DCM")
    wl, i_wl = std.wavelength_nm, std.intensity          # photons / nm
    nu = 1e7 / wl                                         # cm^-1

    nut = r"\tilde{\nu}"
    curves = [   # (label, wavenumber, intensity, style)
        (rf"$I(\lambda)$ simply re-plotted against ${nut}$ (wrong: no $\lambda^2$ factor)",
         nu, i_wl, dict(color="0.55", ls="--")),
        (rf"$I({nut}) = I(\lambda)\cdot\lambda^2$   (photons per cm$^{{-1}}$)",
         *fluorcal.to_wavenumber(wl, i_wl), dict(color="C0")),
        (rf"$I({nut})/{nut}^3$   (transition-dipole-moment representation)",
         *fluorcal.to_tdm(wl, i_wl), dict(color="C3")),
    ]

    fig, ax = plt.subplots(figsize=(7.0, 5.0), constrained_layout=True)
    for label, x, y, st in curves:
        y = y / y.max()
        k = int(np.argmax(y))
        ax.plot(x / 1e3, y, lw=2, label=f"{label}:  peak {x[k]:,.0f} cm$^{{-1}}$", **st)
        ax.plot(x[k] / 1e3, 1.0, "o", ms=5, color=st["color"])
    ax.set_xlabel(rf"Wavenumber ${nut}$ / 10$^3$ cm$^{{-1}}$")
    ax.set_ylabel("Normalised intensity")
    ax.set_ylim(0, 1.05)
    ax.set_xlim(nu.min() / 1e3, nu.max() / 1e3)
    ax.invert_xaxis()                                     # red on the right, as in λ
    top = ax.secondary_xaxis("top", functions=(_inv, _inv))
    top.set_xlabel(r"Wavelength $\lambda$ / nm")
    ax.set_title("DCM in methanol (Gardecki & Maroncelli 1998, Table III)", fontsize=10)
    # Legend below the axes, so it never covers the curves.
    ax.legend(fontsize=9, loc="upper center", bbox_to_anchor=(0.5, -0.16),
              frameon=False, ncol=1)
    fig.savefig(OUT, dpi=150)
    print(f"wrote {OUT} (font: {font})")


if __name__ == "__main__":
    main()
