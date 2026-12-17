"""Spectra, acquisition settings and (sample, blank) measurement pairs.

The central rule of this package is that **every fluorescence spectrum comes with a
solvent blank recorded in exactly the same way** (same excitation wavelength, slits,
integration time, number of scans, detector settings, polarisers, scan range and step).
:class:`Measurement` cannot be constructed without a blank, and the blank must share
the sample's wavelength grid (:func:`check_same_grid`). Instrument files rarely record
the acquisition settings, so the user must enter them (:data:`REQUIRED_SETTINGS`) for
the sample and the blank, and they must agree (:func:`compare_settings`); the GUI also
asks the user to confirm that each blank was measured like its solution.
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
    "Absorption",
    "MissingBlankError",
    "MissingAbsorptionError",
    "GridMismatchError",
    "compare_settings",
    "check_same_grid",
    "SETTINGS_FIELDS",
    "REQUIRED_SETTINGS",
]


class MissingBlankError(ValueError):
    """Raised when a fluorescence spectrum is supplied without its solvent blank."""


class MissingAbsorptionError(ValueError):
    """Raised when a standard is supplied without its absorption spectra."""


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

    def minus(self, other: "Spectrum", source: str | None = None) -> "Spectrum":
        """``self - other`` point by point; the grids must match (no interpolation)."""
        check_same_grid(self, other)
        return Spectrum(self.wavelength.copy(), self.intensity - other.intensity,
                        source=source or f"{self.label} - {other.label}")

    __sub__ = minus


_SAME_GRID_ADVICE = ("A blank (pure solvent) must be scanned over the same range, with the same step, "
                     "as its solution.")


def check_same_grid(a: Spectrum, b: Spectrum, rtol: float = 1e-3) -> None:
    """Raise :class:`GridMismatchError` unless ``a`` and ``b`` share a wavelength grid.

    A blank must be recorded over the same range, with the same step, as its sample:
    no interpolation is ever done to make them match.
    """
    if len(a) != len(b):
        raise GridMismatchError(
            f"'{a.label}' has {len(a)} points ({a.range[0]:g}-{a.range[1]:g} nm) but "
            f"'{b.label}' has {len(b)} points ({b.range[0]:g}-{b.range[1]:g} nm). " + _SAME_GRID_ADVICE
        )
    tol = rtol * max(a.step, 1e-12)
    worst = float(np.max(np.abs(a.wavelength - b.wavelength)))
    if worst > tol:
        raise GridMismatchError(
            f"'{a.label}' and '{b.label}' wavelength axes differ by up to {worst:.3g} nm. "
            + _SAME_GRID_ADVICE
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

#: Settings that must be recorded for every fluorescence spectrum and its blank. The
#: instrument files rarely contain them, so the user enters them (manifest or GUI).
REQUIRED_SETTINGS = (
    "excitation_nm",
    "excitation_slit_nm",
    "emission_slit_nm",
    "integration_time_s",
    "n_scans",
    "intensity_units",
    "signal_mode",
    "excitation_polariser",
    "emission_polariser",
)
# ``instrument_emission_correction`` is not in this list: its only valid value is "off".
# If it is recorded as on, that is an error; the GUI has the user confirm it was off
# (with "measured the same way?") and then records "off".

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
    """Convert a setting to its declared type (see SETTINGS_FIELDS); unknown keys are kept as given."""
    if value is None:
        return None
    typ = SETTINGS_FIELDS.get(key, (None,))[0]
    try:
        if typ is float:
            return float(value)
        if typ is int:
            return int(float(value))  # accept "2" and "2.0"
    except (TypeError, ValueError):
        raise ValueError(f"Setting '{key}' must be a number, not {value!r}") from None
    if isinstance(value, bool):  # YAML turns 'off' into False
        return "on" if value else "off"
    if typ is str:
        return str(value).strip()
    return value


@dataclass
class AcquisitionSettings:
    """How a spectrum was recorded: a mapping of setting name -> value.

    Known settings (:data:`SETTINGS_FIELDS`) are converted to their type; unknown keys are
    kept as given, and compared between sample and blank like the others."""

    values: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self):
        self.values = {k: _normalise_value(k, v) for k, v in dict(self.values).items()
                       if v is not None and v != ""}

    @classmethod
    def of(cls, settings) -> "AcquisitionSettings":
        """``settings`` itself if it already is an AcquisitionSettings, else a new one."""
        return settings if isinstance(settings, cls) else cls(dict(settings or {}))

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

    @property
    def emission_correction_on(self) -> bool:
        """True if the instrument's own emission correction is recorded as on (never allowed)."""
        return str(self.values.get("instrument_emission_correction", "")).lower() in ("on", "true", "yes", "1")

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
class Absorption:
    """Absorption spectra of the solution and of its pure solvent (the absorption blank).

    Both must be recorded in the same cuvette with the same spectrophotometer settings,
    so they share a wavelength grid. Values are absorbance (optical density) for the
    cuvette used for the fluorescence (normally 10 mm).
    """

    sample: Spectrum
    blank: Spectrum | None

    def __post_init__(self):
        if self.blank is None:
            raise MissingAbsorptionError(
                f"{self.sample.label}: no solvent absorption spectrum supplied. The solution's "
                "absorption spectrum must be accompanied by one of the pure solvent, recorded in "
                "the same cuvette with the same settings.")

    def net(self) -> Spectrum:
        """Solvent-subtracted absorbance, after checking the grids match."""
        return self.sample.minus(self.blank, f"{self.sample.label} (solvent-subtracted absorbance)")

    def at(self, wavelength_nm) -> np.ndarray:
        """Solvent-subtracted absorbance at ``wavelength_nm``; NaN outside the scan."""
        net = self.net()
        return np.interp(np.asarray(wavelength_nm, dtype=float), net.wavelength, net.intensity,
                         left=np.nan, right=np.nan)


@dataclass
class Measurement:
    """A fluorescence spectrum and its solvent blank, with the settings of each.

    Parameters
    ----------
    sample, blank
        The spectrum of the fluorophore solution and of the pure solvent (same cuvette
        type, same settings). ``blank`` is mandatory.
    sample_settings, blank_settings
        How each was recorded. Every key in :data:`REQUIRED_SETTINGS` must be given for
        both, with the same values. ``blank_settings`` is **not** assumed to equal
        ``sample_settings``; use :meth:`recorded_identically` when one set describes both.
    absorption
        Absorption spectra of the solution and of its solvent (:class:`Absorption`).
        Required for the standards; optional for spectra that are only being corrected.
    name
        Free-text label (e.g. the standard key or the sample name).
    """

    sample: Spectrum
    blank: Spectrum | None
    sample_settings: AcquisitionSettings = field(default_factory=AcquisitionSettings)
    blank_settings: AcquisitionSettings = field(default_factory=AcquisitionSettings)
    absorption: Absorption | None = None
    name: str = ""

    def __post_init__(self):
        if self.blank is None:
            raise MissingBlankError(
                f"{self.name or self.sample.label}: no solvent blank supplied. Every "
                "fluorescence spectrum must be accompanied by a spectrum of the pure solvent "
                "recorded with identical settings."
            )
        self.sample_settings = AcquisitionSettings.of(self.sample_settings)
        self.blank_settings = AcquisitionSettings.of(self.blank_settings)

    @classmethod
    def recorded_identically(cls, sample: Spectrum, blank: Spectrum, settings, **kwargs) -> "Measurement":
        """A sample and blank that the user confirms were recorded with the same ``settings``.

        Used by the GUI and command line, where the settings are entered once for both.
        """
        settings = AcquisitionSettings.of(settings)
        return cls(sample, blank, settings, AcquisitionSettings(dict(settings.values)), **kwargs)

    def settings_differences(self) -> list[str]:
        return compare_settings(self.sample_settings, self.blank_settings)

    @property
    def absorbance_at_excitation(self) -> float | None:
        """Solvent-subtracted absorbance at the recorded excitation wavelength, from the
        absorption spectra; None if either is missing or λex is outside the scan."""
        lx = self.sample_settings.excitation_nm
        if self.absorption is None or lx is None:
            return None
        a = float(self.absorption.at(lx))
        return None if np.isnan(a) else a

    def net(self) -> Spectrum:
        """Blank-subtracted spectrum (sample - blank), after checking the grids match."""
        return self.sample.minus(self.blank, f"{self.name or self.sample.label} (blank-subtracted)")
