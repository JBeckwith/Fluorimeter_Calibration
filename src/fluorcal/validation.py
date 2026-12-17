"""Checks that the measurements are fit to build (or apply) a correction function.

Every check produces an :class:`Issue` with a severity:

* ``ERROR``   – the correction function will not be built / applied until fixed;
* ``WARNING`` – it will be built, but read the message: the result may be wrong;
* ``INFO``    – something worth knowing, no action needed.
"""

from __future__ import annotations

import enum
from dataclasses import dataclass, field
from typing import Mapping

import numpy as np

from .spectrum import (
    REQUIRED_SETTINGS,
    RESPONSE_DEFINING_FIELDS,
    AcquisitionSettings,
    GridMismatchError,
    Measurement,
    check_same_grid,
    compare_settings,
)
from .standards import STANDARD_ORDER, EmissionStandard, get_standard

__all__ = ["Severity", "Issue", "ValidationReport", "CalibrationError", "validate_measurement",
           "validate_standard_set", "check_settings_compatible"]

#: Settings that must be identical across standards (anything else only warns).
_MUST_MATCH_ACROSS_STANDARDS = ("signal_mode", "excitation_polariser", "emission_polariser",
                                "instrument_emission_correction")


class Severity(enum.IntEnum):
    INFO = 0
    WARNING = 1
    ERROR = 2


@dataclass
class Issue:
    severity: Severity
    subject: str
    message: str

    def __str__(self) -> str:
        return f"[{self.severity.name}] {self.subject}: {self.message}"


@dataclass
class ValidationReport:
    issues: list[Issue] = field(default_factory=list)

    def add(self, severity: Severity, subject: str, message: str) -> None:
        self.issues.append(Issue(severity, subject, message))

    def extend(self, other: "ValidationReport") -> None:
        self.issues.extend(other.issues)

    @property
    def errors(self) -> list[Issue]:
        return [i for i in self.issues if i.severity is Severity.ERROR]

    @property
    def warnings(self) -> list[Issue]:
        return [i for i in self.issues if i.severity is Severity.WARNING]

    @property
    def ok(self) -> bool:
        return not self.errors

    def format(self, min_severity: Severity = Severity.INFO) -> str:
        selected = [i for i in self.issues if i.severity >= min_severity]
        if not selected:
            return "No issues found."
        return "\n".join(str(i) for i in sorted(selected, key=lambda i: -i.severity))

    def to_list(self) -> list[dict]:
        return [dict(severity=i.severity.name, subject=i.subject, message=i.message) for i in self.issues]


class CalibrationError(RuntimeError):
    """Raised when validation finds errors; carries the :class:`ValidationReport`."""

    def __init__(self, report: ValidationReport):
        self.report = report
        super().__init__("Validation failed:\n" + report.format(min_severity=Severity.ERROR))


def _robust_noise(y: np.ndarray) -> float:
    """Point-to-point noise (1 sigma) from the median absolute deviation of the first
    differences: insensitive to peaks and smooth slopes."""
    d = np.diff(np.asarray(y, dtype=float))
    return float(1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2)) + 1e-12


def _looks_clipped(y: np.ndarray) -> bool:
    """True if >= 3 consecutive points sit exactly at the maximum although the data are
    noisy compared with their quantisation step (so exact ties should be rare).

    Low-count integer data legitimately repeat values at a smooth peak; noisy data only
    do so when something (detector, ADC, software) caps the signal.
    """
    top = np.max(y)
    if top <= 0:
        return False
    at_top = np.concatenate(([0], np.isclose(y, top, rtol=1e-12, atol=0).astype(int), [0]))
    edges = np.flatnonzero(np.diff(at_top))
    longest_run = int(np.max(edges[1::2] - edges[::2]))
    if longest_run < 3:
        return False
    steps = np.abs(np.diff(y))
    quantum = float(np.min(steps[steps > 0])) if np.any(steps > 0) else 0.0
    return _robust_noise(y) > 3 * quantum


# ---------------------------------------------------------------------------------------
# One (sample, blank) pair: used for the standards and for spectra to be corrected
# ---------------------------------------------------------------------------------------

def validate_measurement(m: Measurement, subject: str | None = None,
                         max_linear_signal: float | None = None,
                         emission_range: tuple[float, float] | None = None) -> ValidationReport:
    """Check one fluorescence spectrum against its solvent blank (and, if supplied, its
    absorption spectra). ``emission_range`` is where self-absorption matters; default:
    the whole emission scan."""
    rep = ValidationReport()
    subj = subject or m.name or m.sample.label

    # Settings: the required ones must be recorded for both, and everything must agree.
    unrecorded = {role: [k for k in REQUIRED_SETTINGS if st.get(k) in (None, "")]
                  for role, st in (("sample", m.sample_settings), ("blank", m.blank_settings))}
    if unrecorded["sample"] == unrecorded["blank"]:
        unrecorded = {"sample and its blank": unrecorded["sample"]}
    for role, missing in unrecorded.items():
        if missing:
            rep.add(Severity.ERROR, subj,
                    f"Acquisition settings not recorded for the {role}: {', '.join(missing)}. "
                    "Enter how each spectrum was measured; they are needed to confirm that the "
                    "blank was recorded like the sample and that the instrument response is the same.")
    for d in m.settings_differences():
        rep.add(Severity.ERROR, subj,
                f"Sample and blank were not recorded with the same settings -> {d}. Re-measure "
                "the blank with exactly the sample's settings (or correct the record).")
    if str(m.sample_settings.get("instrument_emission_correction", "")).lower() in ("on", "true", "yes", "1"):
        rep.add(Severity.ERROR, subj,
                "The instrument's built-in emission correction was ON. Spectra used to build "
                "(or to be corrected by) this correction function must be the raw, "
                "uncorrected signal (e.g. S1 or S1/R1 on a Horiba, not S1c).")

    # Grid: the blank must be recorded over the same points. Nothing below makes sense otherwise.
    try:
        check_same_grid(m.sample, m.blank)
    except GridMismatchError as exc:
        rep.add(Severity.ERROR, subj, str(exc))
        return rep

    s, b = m.sample.intensity, m.blank.intensity
    if max_linear_signal is not None and np.max(s) > max_linear_signal:
        rep.add(Severity.WARNING, subj,
                f"Peak signal {np.max(s):.3g} exceeds the linear limit you set "
                f"({max_linear_signal:.3g}). Dilute the sample or narrow the EXCITATION slit "
                "(never change the emission slit).")
    if _looks_clipped(s):
        rep.add(Severity.WARNING, subj,
                "Several consecutive points sit exactly at the maximum: the detector may be "
                "saturated / clipped.")
    if np.median(b) < 0:
        rep.add(Severity.WARNING, subj,
                "The blank's median signal is negative: is the dark/background already "
                "subtracted by the software? Use the raw blank.")
    _check_absorption(m, subj, rep, emission_range or m.sample.range)
    return rep


def _check_absorption(m: Measurement, subj: str, rep: ValidationReport,
                      emission_range: tuple[float, float]) -> None:
    """Checks based on the absorption spectra (solution minus solvent).

    * the absorbance at the excitation wavelength should be 0.04 +/- 0.01 (the paper);
    * the solution should hardly absorb over its own emission range (self-absorption).
      With right-angle detection the emitted light crosses about half the cuvette, so
      the fraction lost at wavelength λ is roughly 1 - 10^(-A(λ)/2).
    """
    ab = m.absorption
    if ab is None:
        return
    try:
        net = ab.net()
    except GridMismatchError as exc:
        rep.add(Severity.ERROR, subj, f"Absorption spectra: {exc}")
        return
    lx = m.sample_settings.excitation_nm
    if lx is None:
        return
    lo, hi = net.range
    if not lo <= lx <= hi:
        rep.add(Severity.ERROR, subj,
                f"The absorption spectra ({lo:g}-{hi:g} nm) do not include the excitation "
                f"wavelength {lx:g} nm; scan the absorption from below λex.")
        return
    a = float(ab.at(lx))
    if a <= 0:
        rep.add(Severity.ERROR, subj,
                f"The solvent-subtracted absorbance at {lx:g} nm is {a:.4f} (<= 0). Wrong file, "
                "or solution and solvent spectra swapped?")
        return
    if a > 0.1:
        rep.add(Severity.WARNING, subj,
                f"Absorbance at excitation is {a:.3f} (> 0.1): inner-filter effects and "
                "self-absorption will distort the spectrum. Aim for 0.04 +/- 0.01.")
    elif a > 0.05:
        rep.add(Severity.WARNING, subj, f"Absorbance at excitation is {a:.3f}; the paper used 0.04 +/- 0.01.")
    elif a < 0.02:
        rep.add(Severity.INFO, subj,
                f"Absorbance at excitation is only {a:.3f}; the blank will be a large "
                "fraction of the signal - make sure it is well matched.")
    else:
        rep.add(Severity.INFO, subj, f"Absorbance at excitation {lx:g} nm: {a:.3f}.")

    em_lo, em_hi = emission_range
    if net.range[1] < em_hi:
        rep.add(Severity.WARNING, subj,
                f"The absorption spectra end at {net.range[1]:g} nm, before the end of the emission "
                f"range ({em_hi:g} nm), so self-absorption could not be checked. Scan the "
                f"absorption to at least {em_hi:g} nm.")
        return
    # Self-absorption matters only where the solution actually emits: judge it on the
    # fluorescence points within the emission range that are >= 5% of the peak.
    try:
        fl = m.net()
    except GridMismatchError:
        return  # reported elsewhere
    sel = (fl.wavelength >= em_lo) & (fl.wavelength <= em_hi)
    sel &= fl.intensity >= 0.05 * np.max(fl.intensity[sel], initial=0)
    wl_em = fl.wavelength[sel & (fl.wavelength >= lo)]
    if wl_em.size == 0:
        return
    a_em = np.interp(wl_em, net.wavelength, net.intensity)
    loss = 1 - 10 ** (-np.clip(a_em, 0, None) / 2)
    worst = int(np.argmax(loss))
    if loss[worst] > 0.02:
        rep.add(Severity.WARNING, subj,
                f"The solution absorbs where it emits (A = {a_em[worst]:.3f} at {wl_em[worst]:g} nm): "
                f"self-absorption removes about {100 * loss[worst]:.0f}% of the emission there and "
                "distorts the spectrum. Dilute it.")
    if np.median(a_em) < -0.005:
        rep.add(Severity.WARNING, subj,
                f"The solvent absorbs more than the solution over the emission range (median "
                f"{np.median(a_em):.3f}): were both recorded in the same cuvette, with the same baseline?")


# ---------------------------------------------------------------------------------------
# Standard-specific checks
# ---------------------------------------------------------------------------------------

def _check_excitation(std: EmissionStandard, m: Measurement, rep: ValidationReport) -> None:
    lx = m.sample_settings.excitation_nm
    if lx is None:
        return
    dx = abs(lx - std.excitation_nm)
    if dx > 10:
        rep.add(Severity.WARNING, std.key,
                f"Excited at {lx:g} nm; Table II specifies {std.excitation_nm:g} nm. The "
                "line shape was only verified for +/-10 nm.")
    elif dx > 2:
        rep.add(Severity.INFO, std.key, f"Excited at {lx:g} nm (Table II: {std.excitation_nm:g} nm).")


def _check_coverage_and_signal(std: EmissionStandard, m: Measurement, rep: ValidationReport) -> None:
    lo, hi = std.useful_range_nm
    wl = m.sample.wavelength
    if wl[0] > lo or wl[-1] < hi:
        rep.add(Severity.WARNING, std.key,
                f"Scan {wl[0]:g}-{wl[-1]:g} nm does not cover the whole standard range "
                f"{lo:g}-{hi:g} nm; scan at least {lo - 10:g}-{hi + 10:g} nm.")
    if m.sample.step > 2.0 + 1e-6:
        rep.add(Severity.WARNING, std.key,
                f"Wavelength step is {m.sample.step:g} nm; use 1-2 nm (the standards are "
                "tabulated every 2 nm).")

    net = m.net()
    inside = std.in_range(net.wavelength)
    if not inside.any():
        rep.add(Severity.ERROR, std.key, f"The scan does not reach the standard's range {lo:g}-{hi:g} nm.")
        return
    n_bad = int(np.sum(net.intensity[inside] <= 0))
    if n_bad:
        rep.add(Severity.ERROR, std.key,
                f"{n_bad} points in {lo:g}-{hi:g} nm are <= 0 after blank subtraction. "
                "The signal is too weak or the blank is wrong.")
    frac = np.median(m.blank.intensity[inside] / np.maximum(m.sample.intensity[inside], 1e-30))
    if frac > 0.2:
        rep.add(Severity.WARNING, std.key,
                f"The blank is a median {100 * frac:.0f}% of the sample signal inside the "
                "standard's range: low signal-to-background; any blank mismatch will "
                "bias the correction function.")
    # Peak position sanity (very loose: the instrument response can shift it).
    peak = float(net.wavelength[inside][np.argmax(net.intensity[inside])])
    if abs(peak - std.peak_nm) > 40:
        rep.add(Severity.WARNING, std.key,
                f"Measured emission peaks at {peak:.0f} nm but the standard peaks at "
                f"{std.peak_nm:.0f} nm. Is this the right compound/solvent/file?")


def _check_overlaps(resolved: Mapping[str, Measurement], present: list[str],
                    rep: ValidationReport, min_points: int) -> None:
    """Both scans of each adjacent pair must have points in their common overlap."""
    for lower, upper in zip(present, present[1:]):
        wl_a, wl_b = resolved[lower].sample.wavelength, resolved[upper].sample.wavelength
        lo = max(get_standard(upper).useful_range_nm[0], wl_a[0], wl_b[0])
        hi = min(get_standard(lower).useful_range_nm[1], wl_a[-1], wl_b[-1])
        n = min(int(np.sum((wl_a >= lo) & (wl_a <= hi))), int(np.sum((wl_b >= lo) & (wl_b <= hi))))
        if n < min_points:
            rep.add(Severity.ERROR, f"{lower}/{upper} overlap",
                    f"The two scans share only {max(n, 0)} points inside their spectral overlap "
                    f"({get_standard(upper).useful_range_nm[0]:g}-"
                    f"{get_standard(lower).useful_range_nm[1]:g} nm); at least {min_points} are "
                    "needed to splice them. Extend the scans across the whole overlap.")


def _check_consistency(resolved: Mapping[str, Measurement], present: list[str],
                       rep: ValidationReport) -> None:
    """Settings that shape the instrument response must be the same for every standard."""
    for key in RESPONSE_DEFINING_FIELDS:
        values = {k: resolved[k].sample_settings.get(key) for k in present}
        if len({str(v).lower() for v in values.values() if v is not None}) > 1:
            sev = Severity.ERROR if key in _MUST_MATCH_ACROSS_STANDARDS else Severity.WARNING
            rep.add(sev, "standard set",
                    f"'{key}' differs between standards ({values}). The instrument response depends "
                    "on it, so it must be the same for all six standards and for the spectra "
                    "you later correct.")


def _resolve(measurements: Mapping[str, Measurement], rep: ValidationReport) -> dict[str, Measurement]:
    resolved: dict[str, Measurement] = {}
    for name, m in measurements.items():
        try:
            key = get_standard(name).key
        except KeyError as exc:
            rep.add(Severity.ERROR, str(name), str(exc))
            continue
        if key in resolved:
            rep.add(Severity.ERROR, key, "supplied more than once")
        resolved[key] = m
    return resolved


def validate_standard_set(measurements: Mapping[str, Measurement],
                          require_all: bool = True,
                          max_linear_signal: float | None = None,
                          min_overlap_points: int = 5) -> ValidationReport:
    """Validate the set of standard measurements used to build a correction function.

    Parameters
    ----------
    measurements
        Mapping from standard name (aliases allowed) to its :class:`Measurement`.
    require_all
        If True (default) all six standards must be present. If False, the standards
        given must still be *contiguous* in the series (e.g. TPB, C153, DCM), and the
        correction function will only cover their range.
    """
    rep = ValidationReport()
    resolved = _resolve(measurements, rep)
    present = [k for k in STANDARD_ORDER if k in resolved]
    missing = [k for k in STANDARD_ORDER if k not in resolved]
    if not present:
        rep.add(Severity.ERROR, "standard set", "No standards supplied.")
        return rep
    if require_all and missing:
        rep.add(Severity.ERROR, "standard set",
                f"Missing standard(s): {', '.join(missing)}. All six (each with its solvent "
                "blank) are needed to build a correction function over 310-844 nm.")
    idx = [STANDARD_ORDER.index(k) for k in present]
    contiguous = idx == list(range(idx[0], idx[-1] + 1))
    if not contiguous:
        rep.add(Severity.ERROR, "standard set",
                "The standards supplied are not contiguous in the series "
                f"({', '.join(present)}); adjacent spectra must overlap to be spliced.")
    if len(present) == 1 and not rep.errors:
        rep.add(Severity.WARNING, "standard set",
                "Only one standard: the correction function will cover only its range.")

    grids_ok = True
    for k in present:
        std, m = get_standard(k), resolved[k]
        if m.absorption is None:
            rep.add(Severity.ERROR, k,
                    "No absorption spectra supplied. Every standard needs the absorption spectrum "
                    "of its solution and of its pure solvent (same cuvette, same settings).")
        rep.extend(validate_measurement(m, subject=k, max_linear_signal=max_linear_signal,
                                        emission_range=std.useful_range_nm))
        try:
            check_same_grid(m.sample, m.blank)
        except GridMismatchError:
            grids_ok = False
            continue  # already reported; the remaining checks need sample - blank
        _check_excitation(std, m, rep)
        _check_coverage_and_signal(std, m, rep)

    if contiguous and grids_ok:
        _check_overlaps(resolved, present, rep, min_overlap_points)
    _check_consistency(resolved, present, rep)
    return rep


def check_settings_compatible(cf_settings: Mapping | None, settings: AcquisitionSettings,
                              subject: str) -> ValidationReport:
    """Compare a spectrum's settings with those the correction function was built with."""
    rep = ValidationReport()
    if not cf_settings:
        rep.add(Severity.INFO, subject,
                "The correction function file records no acquisition settings; cannot check "
                "that this spectrum was recorded with the same emission slit / detector / "
                "polarisers.")
        return rep
    ref = AcquisitionSettings({k: v for k, v in cf_settings.items() if k in RESPONSE_DEFINING_FIELDS})
    both = [k for k in RESPONSE_DEFINING_FIELDS if k in ref.values and k in settings.values]
    unrecorded = [k for k in RESPONSE_DEFINING_FIELDS if k in ref.values and k not in settings.values]
    for d in compare_settings(ref, settings, keys=both):
        rep.add(Severity.WARNING, subject,
                f"Setting differs from the one used to build the correction function -> {d}. "
                "The correction function is only valid for the settings it was built with.")
    if unrecorded:
        rep.add(Severity.INFO, subject,
                "Not recorded for this spectrum, so not checked: "
                + ", ".join(f"{k} (correction function: {ref.values[k]})" for k in unrecorded)
                + ". Make sure they were the same.")
    return rep
