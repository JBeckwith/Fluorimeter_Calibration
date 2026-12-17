"""Spectra, acquisition settings and (sample, blank) measurement pairs.

The central rule of this package is that **every fluorescence spectrum comes with a
solvent blank recorded in exactly the same way** (same excitation wavelength, slits,
integration time, number of scans, detector settings, polarisers, scan range and step).
:class:`Measurement` cannot be constructed without a blank, and
:func:`compare_settings` / :func:`check_same_grid` are what the validation layer uses
to enforce "the same way".
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Mapping

import numpy as np

__all__ = [
    "Spectrum",
    "AcquisitionSettings",
    "Measurement",
    "MissingBlankError",
    "GridMismatchError",
    "compare_settings",
    "check_same_grid",
    "SETTINGS_FIELDS",
]


class MissingBlankError(ValueError):
    """Raised when a fluorescence spectrum is supplied without its solvent blank."""


class GridMismatchError(ValueError):
    """Raised when a sample and its blank were not recorded on the same wavelength grid."""


@dataclass
class Spectrum:
    """An emission spectrum: intensity versus emission wavelength (nm).

    Wavelengths are sorted ascending on construction; duplicates are rejected.
    """

    wavelength: np.ndarray
    intensity: np.ndarray
    source: str = ""

    def __post_init__(self):
        wl = np.asarray(self.wavelength, dtype=float).ravel()
        it = np.asarray(self.intensity, dtype=float).ravel()
        if wl.shape != it.shape:
            raise ValueError(
                f"{self.label}: wavelength ({wl.size}) and intensity ({it.size}) lengths differ"
            )
        if wl.size < 3:
            raise ValueError(f"{self.label}: a spectrum needs at least 3 points, got {wl.size}")
        if not (np.all(np.isfinite(wl)) and np.all(np.isfinite(it))):
            raise ValueError(f"{self.label}: contains NaN or infinite values")
        order = np.argsort(wl, kind="stable")
        wl, it = wl[order], it[order]
        if np.any(np.diff(wl) <= 0):
            raise ValueError(f"{self.label}: duplicate wavelength values")
        self.wavelength, self.intensity = wl, it

    @property
    def label(self) -> str:
        return self.source or "spectrum"

    @property
    def step(self) -> float:
        """Median wavelength step (nm)."""
        return float(np.median(np.diff(self.wavelength)))

    @property
    def range(self) -> tuple[float, float]:
        return float(self.wavelength[0]), float(self.wavelength[-1])

    def __len__(self) -> int:
        return self.wavelength.size

    def __sub__(self, other: "Spectrum") -> "Spectrum":
        check_same_grid(self, other)
        return Spectrum(self.wavelength.copy(), self.intensity - other.intensity,
                        source=f"{self.label} - {other.label}")


def check_same_grid(a: Spectrum, b: Spectrum, rtol: float = 1e-3) -> None:
    """Raise :class:`GridMismatchError` unless ``a`` and ``b`` share a wavelength grid.

    A blank must be recorded over the same range, with the same step, as its sample:
    no interpolation is ever done to make them match.
    """
    if len(a) != len(b):
        raise GridMismatchError(
            f"'{a.label}' has {len(a)} points ({a.range[0]:g}-{a.range[1]:g} nm) but "
            f"'{b.label}' has {len(b)} points ({b.range[0]:g}-{b.range[1]:g} nm). "
            "The blank must be scanned over the same range with the same step as the sample."
        )
    tol = rtol * max(a.step, 1e-12)
    worst = float(np.max(np.abs(a.wavelength - b.wavelength)))
    if worst > tol:
        raise GridMismatchError(
            f"'{a.label}' and '{b.label}' wavelength axes differ by up to {worst:.3g} nm. "
            "The blank must be scanned over the same range with the same step as the sample."
        )


#: Recognised acquisition-setting fields: name -> (type, human description).
SETTINGS_FIELDS: dict[str, tuple[type, str]] = {
    "excitation_nm": (float, "Excitation wavelength (nm)"),
    "excitation_slit_nm": (float, "Excitation bandpass (nm)"),
    "emission_slit_nm": (float, "Emission bandpass (nm)"),
    "integration_time_s": (float, "Integration / dwell time per point (s)"),
    "n_scans": (int, "Number of averaged scans"),
    "detector_voltage_V": (float, "PMT / detector voltage (V)"),
    "signal_mode": (str, "Signal channel, e.g. 'S1/R1' or 'S1' (must be uncorrected)"),
    "instrument_emission_correction": (str, "Instrument's own emission correction (must be 'off')"),
    "excitation_polariser": (str, "Excitation polariser ('none' or angle)"),
    "emission_polariser": (str, "Emission polariser ('none' or angle)"),
    "temperature_C": (float, "Sample temperature (deg C)"),
    "cuvette_path_mm": (float, "Cuvette path length (mm)"),
    "intensity_units": (str, "Units of the intensity column, e.g. 'cps', 'counts', 'a.u.'"),
}

#: Settings that change the *shape* of the instrument response, so must be identical
#: for all six standards and for any spectrum later corrected with the result.
RESPONSE_DEFINING_FIELDS = (
    "emission_slit_nm",
    "detector_voltage_V",
    "signal_mode",
    "instrument_emission_correction",
    "excitation_polariser",
    "emission_polariser",
)


def _normalise_value(key: str, value: Any) -> Any:
    if value is None:
        return None
    typ = SETTINGS_FIELDS.get(key, (None,))[0]
    if typ is float:
        return float(value)
    if typ is int:
        return int(value)
    if isinstance(value, bool):  # YAML turns 'off' into False
        return "on" if value else "off"
    if typ is str:
        return str(value).strip()
    return value


@dataclass
class AcquisitionSettings:
    """How a spectrum was recorded. Unknown keys are kept in ``extra`` and compared too."""

    values: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self):
        self.values = {k: _normalise_value(k, v) for k, v in dict(self.values).items()
                       if v is not None and v != ""}

    @classmethod
    def from_mapping(cls, *mappings: Mapping[str, Any] | None) -> "AcquisitionSettings":
        """Merge several mappings (later ones win), e.g. common settings + per-file settings."""
        merged: dict[str, Any] = {}
        for m in mappings:
            if m:
                merged.update(m)
        return cls(merged)

    def get(self, key: str, default=None):
        return self.values.get(key, default)

    @property
    def excitation_nm(self) -> float | None:
        return self.values.get("excitation_nm")

    def counts_per_unit(self) -> float | None:
        """Factor converting intensity values to detected photon counts, if knowable.

        If the intensity is a rate (cps) and the integration time is known, one data
        point corresponds to ``intensity * integration_time * n_scans`` counts. If the
        units are ``counts`` the factor is 1 (divided by n_scans if the file holds the
        average of several scans). Otherwise ``None``.
        """
        units = str(self.values.get("intensity_units", "")).lower()
        t = self.values.get("integration_time_s")
        n = self.values.get("n_scans", 1) or 1
        if units in ("counts", "count", "photons"):
            return float(n)
        if units in ("cps", "counts/s", "counts per second", "hz") and t:
            return float(t) * float(n)
        return None

    def as_dict(self) -> dict[str, Any]:
        return dict(self.values)


def compare_settings(a: AcquisitionSettings, b: AcquisitionSettings,
                     keys=None, rtol: float = 1e-6) -> list[str]:
    """Return human-readable differences between two sets of settings.

    A key recorded for one spectrum but not the other counts as a difference: if you
    know a setting for the sample you must also state it for the blank.
    """
    diffs = []
    ks = sorted(set(a.values) | set(b.values)) if keys is None else list(keys)
    for k in ks:
        va, vb = a.values.get(k), b.values.get(k)
        if va is None and vb is None:
            continue
        if va is None or vb is None:
            diffs.append(f"{k}: {va!r} vs {vb!r} (recorded for only one of the two)")
            continue
        if isinstance(va, (int, float)) and isinstance(vb, (int, float)):
            if not math.isclose(float(va), float(vb), rel_tol=rtol, abs_tol=1e-9):
                diffs.append(f"{k}: {va!r} vs {vb!r}")
        elif str(va).strip().lower() != str(vb).strip().lower():
            diffs.append(f"{k}: {va!r} vs {vb!r}")
    return diffs


@dataclass
class Measurement:
    """A fluorescence spectrum and its solvent blank, with the settings of each.

    Parameters
    ----------
    sample, blank
        The spectrum of the fluorophore solution and of the pure solvent (same cuvette
        type, same settings). ``blank`` is mandatory.
    sample_settings, blank_settings
        How each was recorded. If ``blank_settings`` is omitted it is **not** assumed to
        equal ``sample_settings``; validation will flag every setting as unconfirmed.
    absorbance_at_excitation
        Optional absorbance (OD, 1 cm) of the sample at the excitation wavelength.
    name
        Free-text label (e.g. the standard key or the sample name).
    """

    sample: Spectrum
    blank: Spectrum | None
    sample_settings: AcquisitionSettings = field(default_factory=AcquisitionSettings)
    blank_settings: AcquisitionSettings = field(default_factory=AcquisitionSettings)
    absorbance_at_excitation: float | None = None
    name: str = ""

    def __post_init__(self):
        if self.blank is None:
            raise MissingBlankError(
                f"{self.name or self.sample.label}: no solvent blank supplied. Every "
                "fluorescence spectrum must be accompanied by a spectrum of the pure solvent "
                "recorded with identical settings."
            )
        if not isinstance(self.sample_settings, AcquisitionSettings):
            self.sample_settings = AcquisitionSettings(dict(self.sample_settings or {}))
        if not isinstance(self.blank_settings, AcquisitionSettings):
            self.blank_settings = AcquisitionSettings(dict(self.blank_settings or {}))

    def settings_differences(self) -> list[str]:
        return compare_settings(self.sample_settings, self.blank_settings)

    def net(self) -> Spectrum:
        """Blank-subtracted spectrum (sample - blank), after checking the grids match."""
        check_same_grid(self.sample, self.blank)
        return Spectrum(self.sample.wavelength.copy(),
                        self.sample.intensity - self.blank.intensity,
                        source=f"{self.name or self.sample.label} (blank-subtracted)")
