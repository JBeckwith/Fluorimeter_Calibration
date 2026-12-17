"""Checks that the measurements are fit to build (or apply) a correction function.

Every check produces an :class:`Issue` with a severity:

* ``ERROR``   – the correction function will not be built / applied until fixed;
* ``WARNING`` – it will be built, but read the message: the result may be wrong;
* ``INFO``    – something worth knowing, no action needed.
"""

from __future__ import annotations

import enum
from dataclasses import dataclass, field
from typing import Iterable, Mapping

import numpy as np

from .spectrum import (
    RESPONSE_DEFINING_FIELDS,
    AcquisitionSettings,
    GridMismatchError,
    Measurement,
    check_same_grid,
    compare_settings,
)
from .standards import STANDARD_ORDER, EmissionStandard, get_standard

__all__ = ["Severity", "Issue", "ValidationReport", "validate_measurement",
           "validate_standard_set", "CalibrationError"]


class CalibrationError(RuntimeError):
    """Raised when validation finds errors; carries the :class:`ValidationReport`."""

    def __init__(self, report: "ValidationReport"):
        self.report = report
        super().__init__("Validation failed:\n" + report.format(min_severity=Severity.ERROR))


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
        sel = [i for i in self.issues if i.severity >= min_severity]
        if not sel:
            return "No issues found."
        return "\n".join(str(i) for i in sorted(sel, key=lambda i: -i.severity))

    def raise_if_errors(self) -> None:
        if not self.ok:
            raise CalibrationError(self)

    def to_list(self) -> list[dict]:
        return [dict(severity=i.severity.name, subject=i.subject, message=i.message) for i in self.issues]


# ---------------------------------------------------------------------------------------
# Generic (sample, blank) checks: used both for standards and for spectra to be corrected
# ---------------------------------------------------------------------------------------

def validate_measurement(m: Measurement, subject: str | None = None,
                         max_linear_signal: float | None = None) -> ValidationReport:
    """Check one fluorescence spectrum against its solvent blank."""
    rep = ValidationReport()
    subj = subject or m.name or m.sample.label

    # 1. Grid: the blank must be recorded over the same points.
    try:
        check_same_grid(m.sample, m.blank)
    except GridMismatchError as exc:
        rep.add(Severity.ERROR, subj, str(exc))

    # 2. Settings: everything recorded for one must be recorded, identically, for the other.
    if not m.sample_settings.values and not m.blank_settings.values:
        rep.add(Severity.ERROR, subj,
                "No acquisition settings recorded for the sample or the blank. State at least "
                "the excitation wavelength, slits and integration time for both so that "
                "'measured the same way' can be checked.")
    for d in m.settings_differences():
        rep.add(Severity.ERROR, subj,
                f"Sample and blank were not recorded with the same settings -> {d}. Re-measure "
                "the blank with exactly the sample's settings (or correct the record).")
    for key in ("excitation_nm",):
        if m.sample_settings.get(key) is None:
            rep.add(Severity.ERROR, subj, f"'{key}' is not recorded for the sample.")

    ic = str(m.sample_settings.get("instrument_emission_correction", "")).lower()
    if ic in ("on", "true", "yes", "1"):
        rep.add(Severity.ERROR, subj,
                "The instrument's built-in emission correction was ON. Spectra used to build "
                "(or to be corrected by) this correction function must be the raw, "
                "uncorrected signal (e.g. S1 or S1/R1 on a Horiba, not S1c).")

    if rep.errors and any("same range" in i.message for i in rep.errors):
        return rep  # nothing below makes sense without a common grid

    s, b = m.sample.intensity, m.blank.intensity

    # 3. Saturation / non-linearity.
    if max_linear_signal is not None and np.max(s) > max_linear_signal:
        rep.add(Severity.WARNING, subj,
                f"Peak signal {np.max(s):.3g} exceeds the linear limit you set "
                f"({max_linear_signal:.3g}). Dilute the sample or narrow the slits.")
    top = np.sort(s)[-4:]
    if np.max(s) > 0 and np.all(np.isclose(top, top[-1], rtol=1e-9)):
        rep.add(Severity.WARNING, subj,
                "The four highest points have identical values: the detector may be "
                "saturated / clipped.")

    # 4. Blank level.
    if np.median(b) < 0:
        rep.add(Severity.WARNING, subj,
                "The blank's median signal is negative: is the dark/background already "
                "subtracted by the software? Use the raw blank.")
    if m.absorbance_at_excitation is not None:
        a = float(m.absorbance_at_excitation)
        if a > 0.1:
            rep.add(Severity.WARNING, subj,
                    f"Absorbance at excitation is {a:.3f} (> 0.1): inner-filter effects and "
                    "self-absorption will distort the spectrum. Aim for 0.04 +/- 0.01.")
        elif a > 0.05:
            rep.add(Severity.WARNING, subj,
                    f"Absorbance at excitation is {a:.3f}; the paper used 0.04 +/- 0.01.")
        elif a < 0.02:
            rep.add(Severity.INFO, subj,
                    f"Absorbance at excitation is only {a:.3f}; the blank will be a large "
                    "fraction of the signal - make sure it is well matched.")
    return rep


# ---------------------------------------------------------------------------------------
# Standard-specific checks
# ---------------------------------------------------------------------------------------

def _raman_check(std: EmissionStandard, m: Measurement, rep: ValidationReport) -> None:
    """Look for the solvent Raman band of the blank where the excitation implies it is."""
    lx = m.blank_settings.get("excitation_nm") or m.sample_settings.get("excitation_nm")
    if lx is None:
        return
    lr = std.expected_raman_nm(lx)
    wl, b = m.blank.wavelength, m.blank.intensity
    win = (wl > lr - 15) & (wl < lr + 15)
    if win.sum() < 7 or wl[0] > lr - 8 or wl[-1] < lr + 8:
        return  # Raman band not inside the scan
    seg = b[win]
    base = np.median(b[(wl > lr + 20) & (wl < lr + 45)]) if np.any((wl > lr + 20) & (wl < lr + 45)) else np.min(seg)
    noise = np.std(np.diff(b)) / np.sqrt(2) + 1e-12
    peak = float(wl[win][np.argmax(seg)])
    height = float(np.max(seg) - base)
    if height < 5 * noise:
        rep.add(Severity.INFO, std.key,
                f"No clear solvent Raman band in the blank near {lr:.0f} nm (expected for "
                f"{lx:g} nm excitation). Not necessarily a problem.")
        return
    if abs(peak - lr) > 6:
        rep.add(Severity.WARNING, std.key,
                f"The blank's Raman band is at {peak:.1f} nm, expected {lr:.1f} nm for "
                f"{lx:g} nm excitation in {std.solvent}. Was the blank excited at the same "
                "wavelength as the sample, and is the wavelength calibration right?")
    # Compare with the same band in the sample, if the band is clear of the emission.
    lo, hi = std.useful_range_nm
    if lr < lo - 10:
        s = m.sample.intensity[win]
        sb = float(np.max(s) - np.median(m.sample.intensity[(wl > lr + 20) & (wl < lr + 45)])) \
            if np.any((wl > lr + 20) & (wl < lr + 45)) else None
        if sb is not None and height > 20 * noise and sb > 0:
            ratio = sb / height
            if not 0.6 < ratio < 1.5:
                rep.add(Severity.WARNING, std.key,
                        f"The Raman band is {ratio:.2f}x as strong in the sample as in the "
                        "blank (expected ~1). The two were probably not recorded with the "
                        "same slits / integration time / detector voltage.")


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

    present = [k for k in STANDARD_ORDER if k in resolved]
    missing = [k for k in STANDARD_ORDER if k not in resolved]
    if require_all and missing:
        rep.add(Severity.ERROR, "standard set",
                f"Missing standard(s): {', '.join(missing)}. All six (each with its solvent "
                "blank) are needed to build a correction function over 310-844 nm.")
    if not present:
        rep.add(Severity.ERROR, "standard set", "No standards supplied.")
        return rep
    idx = [STANDARD_ORDER.index(k) for k in present]
    if idx != list(range(idx[0], idx[-1] + 1)):
        rep.add(Severity.ERROR, "standard set",
                "The standards supplied are not contiguous in the series "
                f"({', '.join(present)}); adjacent spectra must overlap to be spliced.")
    if len(present) < 2 and not rep.errors:
        rep.add(Severity.WARNING, "standard set",
                "Only one standard: the correction function will cover only its range.")

    for k in present:
        std, m = get_standard(k), resolved[k]
        rep.extend(validate_measurement(m, subject=k, max_linear_signal=max_linear_signal))
        if any(i.subject == k and "same range" in i.message for i in rep.errors):
            continue

        lx = m.sample_settings.get("excitation_nm")
        if lx is not None:
            dx = abs(lx - std.excitation_nm)
            if dx > 10:
                rep.add(Severity.WARNING, k,
                        f"Excited at {lx:g} nm; Table II specifies {std.excitation_nm:g} nm. The "
                        "line shape was only verified for +/-10 nm.")
            elif dx > 2:
                rep.add(Severity.INFO, k, f"Excited at {lx:g} nm (Table II: {std.excitation_nm:g} nm).")

        # Coverage of the Table III range, and of the overlaps with neighbours.
        lo, hi = std.useful_range_nm
        wl = m.sample.wavelength
        if wl[0] > lo or wl[-1] < hi:
            rep.add(Severity.WARNING, k,
                    f"Scan {wl[0]:g}-{wl[-1]:g} nm does not cover the whole standard range "
                    f"{lo:g}-{hi:g} nm; scan at least {lo - 10:g}-{hi + 10:g} nm.")
        for nb in (std.index - 1, std.index + 1):
            if 0 <= nb < len(STANDARD_ORDER) and STANDARD_ORDER[nb] in resolved:
                nstd = get_standard(STANDARD_ORDER[nb])
                olo, ohi = max(lo, nstd.useful_range_nm[0]), min(hi, nstd.useful_range_nm[1])
                n_in = int(np.sum((wl >= olo) & (wl <= ohi)))
                if n_in < min_overlap_points:
                    rep.add(Severity.ERROR, k,
                            f"Only {n_in} points inside the {olo:g}-{ohi:g} nm overlap with "
                            f"{nstd.key}; the spectra cannot be spliced. Extend the scan.")

        if m.sample.step > 2.0 + 1e-6:
            rep.add(Severity.WARNING, k,
                    f"Wavelength step is {m.sample.step:g} nm; use 1-2 nm (the standards are "
                    "tabulated every 2 nm).")

        # Net signal must be positive across the standard's range.
        try:
            net = m.net()
        except GridMismatchError:
            continue
        inside = (net.wavelength >= lo) & (net.wavelength <= hi)
        if inside.any():
            n_bad = int(np.sum(net.intensity[inside] <= 0))
            if n_bad:
                rep.add(Severity.ERROR, k,
                        f"{n_bad} points in {lo:g}-{hi:g} nm are <= 0 after blank subtraction. "
                        "The signal is too weak or the blank is wrong.")
            frac = np.median(m.blank.intensity[inside] / np.maximum(m.sample.intensity[inside], 1e-30))
            if frac > 0.2:
                rep.add(Severity.WARNING, k,
                        f"The blank is a median {100 * frac:.0f}% of the sample signal inside the "
                        "standard's range: low signal-to-background; any blank mismatch will "
                        "bias the correction function.")
            # Peak position sanity (very loose: instrument response can shift it).
            pk = float(net.wavelength[np.argmax(np.where(inside, net.intensity, -np.inf))])
            if abs(pk - std.peak_nm) > 40:
                rep.add(Severity.WARNING, k,
                        f"Measured emission peaks at {pk:.0f} nm but the standard peaks at "
                        f"{std.peak_nm:.0f} nm. Is this the right compound/solvent/file?")
        _raman_check(std, m, rep)

    # Cross-standard consistency of response-defining settings.
    for key in RESPONSE_DEFINING_FIELDS:
        vals = {k: resolved[k].sample_settings.get(key) for k in present}
        distinct = {str(v).lower() for v in vals.values() if v is not None}
        if len(distinct) > 1:
            sev = Severity.ERROR if key in ("signal_mode", "excitation_polariser",
                                            "emission_polariser", "instrument_emission_correction") \
                else Severity.WARNING
            rep.add(sev, "standard set",
                    f"'{key}' differs between standards ({vals}). The instrument response depends "
                    "on it, so it must be the same for all six standards and for the spectra "
                    "you later correct.")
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


def iter_messages(issues: Iterable[Issue]):
    for i in issues:
        yield str(i)
