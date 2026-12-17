"""The six secondary emission standards of Gardecki & Maroncelli (1998).

J. A. Gardecki and M. Maroncelli, "Set of Secondary Emission Standards for
Calibration of the Spectral Responsivity in Emission Spectroscopy",
Appl. Spectrosc. 52, 1179-1189 (1998). doi:10.1366/0003702981945192

Table II of the paper gives the solvent, the excitation wavelength and the useful
emission range (the region where the intensity is above 10 % of the peak) of each
standard; Table III gives the standard (technical) emission spectra in photometric
units (photons / nm) at 2 nm steps. Both are reproduced here; the Table III values
live in ``data/gardecki_maroncelli_1998_table3.csv``.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from functools import lru_cache
from importlib import resources
from typing import Any, Mapping

import numpy as np

__all__ = [
    "EmissionStandard",
    "STANDARD_ORDER",
    "get_standard",
    "all_standards",
    "resolve_standard_name",
    "in_splice_order",
]

#: Order in which the standards are spliced together (blue to red).
STANDARD_ORDER: tuple[str, ...] = (
    "tryptophan",
    "alpha-NPO",
    "TPB",
    "coumarin153",
    "DCM",
    "LDS751",
)

# Table II of the paper, plus the CAS numbers and the dominant solvent Raman shift
# (used to place the Raman band in simulated data, and quoted in the protocol).
_TABLE_II = {
    "tryptophan": dict(
        display_name="Tryptophan",
        full_name="L-Tryptophan",
        solvent="water",
        excitation_nm=265.0,
        cas="54-12-6",
        raman_shift_cm1=3400.0,  # O-H stretch of water
    ),
    "alpha-NPO": dict(
        display_name="α-NPO",
        full_name="alpha-NPO (2-(1-naphthyl)-5-phenyloxazole)",
        solvent="methanol",
        excitation_nm=315.0,
        cas="846-63-9",
        raman_shift_cm1=2900.0,  # C-H stretches of methanol (2835/2945)
    ),
    "TPB": dict(
        display_name="TPB",
        full_name="1,1,4,4-Tetraphenyl-1,3-butadiene",
        solvent="cyclohexane",
        excitation_nm=340.0,
        cas="1450-63-1",
        raman_shift_cm1=2900.0,  # C-H stretches of cyclohexane (2853/2923/2938)
    ),
    "coumarin153": dict(
        display_name="Coumarin 153",
        full_name="Coumarin 153 (Coumarin 540A)",
        solvent="methanol",
        excitation_nm=400.0,
        cas="53518-18-6",
        raman_shift_cm1=2900.0,
    ),
    "DCM": dict(
        display_name="DCM",
        full_name="DCM (4-(dicyanomethylene)-2-methyl-6-(4-dimethylaminostyryl)-4H-pyran)",
        solvent="methanol",
        excitation_nm=460.0,
        cas="51325-91-8",
        raman_shift_cm1=2900.0,
    ),
    "LDS751": dict(
        display_name="LDS 751",
        full_name="LDS 751 (Exciton; similar to Styryl 8)",
        solvent="methanol",
        excitation_nm=550.0,
        cas="N/A (proprietary, Exciton)",
        raman_shift_cm1=2900.0,
    ),
}

_ALIASES = {
    "trp": "tryptophan",
    "tryptophan": "tryptophan",
    "l-tryptophan": "tryptophan",
    "npo": "alpha-NPO",
    "a-npo": "alpha-NPO",
    "alpha-npo": "alpha-NPO",
    "alphanpo": "alpha-NPO",
    "α-npo": "alpha-NPO",
    "tpb": "TPB",
    "tetraphenylbutadiene": "TPB",
    "c153": "coumarin153",
    "153": "coumarin153",
    "coumarin153": "coumarin153",
    "coumarin 153": "coumarin153",
    "coumarin-153": "coumarin153",
    "coumarin540a": "coumarin153",
    "dcm": "DCM",
    "lds": "LDS751",
    "lds751": "LDS751",
    "lds 751": "LDS751",
    "lds-751": "LDS751",
}


def resolve_standard_name(name: str) -> str:
    """Map a user-supplied name (e.g. ``"C153"``, ``"lds 751"``) to its canonical key."""
    key = name.strip().lower().replace("_", "-")
    if key in _ALIASES:
        return _ALIASES[key]
    key2 = key.replace("-", "").replace(" ", "")
    for alias, canon in _ALIASES.items():
        if alias.replace("-", "").replace(" ", "") == key2:
            return canon
    raise KeyError(
        f"Unknown emission standard {name!r}. Known standards: {', '.join(STANDARD_ORDER)}"
    )


@dataclass(frozen=True)
class EmissionStandard:
    """One secondary emission standard (Table II + Table III of the paper)."""

    key: str
    display_name: str
    full_name: str
    solvent: str
    excitation_nm: float
    cas: str
    raman_shift_cm1: float
    wavelength_nm: np.ndarray = field(repr=False)
    intensity: np.ndarray = field(repr=False)

    @property
    def useful_range_nm(self) -> tuple[float, float]:
        """Emission range tabulated in Table III (intensity > 10 % of peak)."""
        return float(self.wavelength_nm[0]), float(self.wavelength_nm[-1])

    def in_range(self, wavelength_nm) -> np.ndarray:
        """Boolean mask: which wavelengths lie inside the Table III range."""
        lo, hi = self.useful_range_nm
        wl = np.asarray(wavelength_nm, dtype=float)
        return (wl >= lo - 1e-9) & (wl <= hi + 1e-9)

    @property
    def peak_nm(self) -> float:
        return float(self.wavelength_nm[np.argmax(self.intensity)])

    def expected_raman_nm(self, excitation_nm: float | None = None) -> float:
        """Wavelength of the dominant solvent Raman band for a given excitation."""
        lx = self.excitation_nm if excitation_nm is None else float(excitation_nm)
        return 1.0 / (1.0 / lx - self.raman_shift_cm1 * 1e-7)

    def __call__(self, wavelength_nm) -> np.ndarray:
        """Standard spectrum interpolated (shape-preserving PCHIP) onto ``wavelength_nm``.

        Points outside the tabulated range return NaN: the standard is only defined
        there, and the paper explicitly restricts its use to that region.
        """
        wl = np.asarray(wavelength_nm, dtype=float)
        out = np.full(wl.shape, np.nan)
        inside = self.in_range(wl)
        out[inside] = _interpolator(self.key)(wl[inside])
        return out


@lru_cache(maxsize=None)
def _table_iii() -> dict[str, tuple[np.ndarray, np.ndarray]]:
    text = resources.files("fluorcal").joinpath("data/gardecki_maroncelli_1998_table3.csv").read_text()
    rows = [r for r in csv.reader(line for line in text.splitlines() if not line.startswith("#"))]
    header, rows = rows[0], rows[1:]
    assert header == ["standard", "wavelength_nm", "intensity"], header
    out: dict[str, tuple[list, list]] = {}
    for name, wl, inten in rows:
        out.setdefault(name, ([], []))
        out[name][0].append(float(wl))
        out[name][1].append(float(inten))
    return {k: (np.array(v[0]), np.array(v[1])) for k, v in out.items()}


@lru_cache(maxsize=None)
def _interpolator(key: str):
    from scipy.interpolate import PchipInterpolator  # deferred: scipy.interpolate is slow to import

    wl, inten = _table_iii()[key]
    return PchipInterpolator(wl, inten, extrapolate=False)


@lru_cache(maxsize=None)
def get_standard(name: str) -> EmissionStandard:
    """Return the :class:`EmissionStandard` for ``name`` (aliases accepted)."""
    key = resolve_standard_name(name)
    wl, inten = _table_iii()[key]
    wl.setflags(write=False)
    inten.setflags(write=False)
    return EmissionStandard(key=key, wavelength_nm=wl, intensity=inten, **_TABLE_II[key])


def all_standards() -> list[EmissionStandard]:
    """All six standards in splice order."""
    return [get_standard(k) for k in STANDARD_ORDER]


def in_splice_order(by_name: Mapping[str, Any]) -> dict[str, Any]:
    """Re-key a ``{standard name or alias: value}`` mapping by canonical key, in splice
    order (blue to red)."""
    by_key = {get_standard(k).key: v for k, v in by_name.items()}
    return {k: by_key[k] for k in STANDARD_ORDER if k in by_key}
