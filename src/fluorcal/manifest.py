"""The calibration manifest: one YAML file describing a full calibration run.

A manifest lists, for each standard, four files (fluorescence of the solution and of
its solvent blank; absorption of the solution and of the solvent) and the settings
the fluorescence spectra were recorded with. It is what the command-line tool reads
and what the GUI saves, so a calibration can always be re-run and audited later.
See ``write_template`` for the layout.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

from .io import read_spectrum
from .spectrum import (Absorption, AcquisitionSettings, Measurement, MissingAbsorptionError,
                       MissingBlankError)
from .standards import STANDARD_ORDER, get_standard

__all__ = ["Calibration", "load_manifest", "save_manifest", "write_template"]


@dataclass
class Calibration:
    """Everything a manifest describes, with the spectra loaded."""

    measurements: dict[str, Measurement]
    #: Resolved paths per standard: {"sample", "blank", "abs_sample", "abs_blank"} -> Path
    files: dict[str, dict[str, Path]] = field(default_factory=dict)
    instrument: str = ""
    operator: str = ""
    date: str = ""
    notes: str = ""
    options: dict[str, Any] = field(default_factory=dict)
    raw: dict[str, Any] = field(default_factory=dict)
    path: Path | None = None


def _resolve(base: Path, p: str) -> Path:
    q = Path(p).expanduser()
    return q if q.is_absolute() else (base / q)


def _file_entry(e) -> dict:
    """A file entry may be just a path, or a mapping with 'file' (+ 'settings', 'loader')."""
    return {"file": e} if isinstance(e, str) else dict(e or {})


def _load_pair(manifest: Path, name: str, what: str, entry: dict, loader: dict, missing_error):
    """Read the 'sample' and 'blank' files of ``entry``; both are mandatory.

    Returns ``(spectra, paths, (sample_entry, blank_entry))``."""
    smp, blk = _file_entry(entry.get("sample")), _file_entry(entry.get("blank"))
    if not smp.get("file"):
        raise ValueError(f"{manifest}: standard '{name}' has no {what} sample file")
    if not blk.get("file"):
        raise missing_error(
            f"{manifest}: standard '{name}' has no {what} blank file. Every {what} spectrum of a "
            "solution must be accompanied by one of the pure solvent, recorded the same way.")
    spectra, paths = [], []
    for role, e in (("sample", smp), ("blank", blk)):
        fp = _resolve(manifest.parent, e["file"])
        if not fp.is_file():
            raise FileNotFoundError(f"{manifest}: standard '{name}': {what} {role} file not found: {fp}")
        spectra.append(read_spectrum(fp, **{**loader, **(e.get("loader") or {})}))
        paths.append(fp)
    return spectra, paths, (smp, blk)


def load_manifest(path: str | Path) -> Calibration:
    """Load a manifest YAML and the spectra it points to (relative paths are relative
    to the manifest's folder)."""
    path = Path(path)
    doc = yaml.safe_load(path.read_text()) or {}
    loader = dict(doc.get("loader") or {})
    absorption_loader = dict(doc.get("absorption_loader") or {})
    common = dict(doc.get("common_settings") or {})
    stds = doc.get("standards") or {}
    if not isinstance(stds, dict):
        raise ValueError(f"{path}: 'standards' must be a mapping of standard name -> entry")
    meas: dict[str, Measurement] = {}
    files: dict[str, dict[str, Path]] = {}
    for name, entry in stds.items():
        key = get_standard(name).key
        entry = entry or {}
        if "absorbance_at_excitation" in entry:
            raise ValueError(
                f"{path}: standard '{name}': 'absorbance_at_excitation' is no longer used. Supply "
                "the absorption spectra instead (absorption: {sample: ..., blank: ...}); the "
                "absorbance at the excitation wavelength is read from them.")
        (sample, blank), fl_paths, (smp, blk) = _load_pair(path, name, "fluorescence", entry, loader,
                                                           MissingBlankError)
        if not entry.get("absorption"):
            raise MissingAbsorptionError(
                f"{path}: standard '{name}' has no absorption spectra. Every standard needs the "
                "absorption spectrum of its solution and of its pure solvent "
                "(absorption: {sample: ..., blank: ...}).")
        (a_sample, a_blank), ab_paths, _ = _load_pair(path, name, "absorption", dict(entry["absorption"]),
                                                      absorption_loader, MissingAbsorptionError)
        files[key] = dict(zip(("sample", "blank", "abs_sample", "abs_blank"), fl_paths + ab_paths))
        shared = dict(entry.get("settings") or {})
        meas[key] = Measurement(
            sample=sample,
            blank=blank,
            sample_settings=AcquisitionSettings.from_mapping(common, shared, smp.get("settings")),
            blank_settings=AcquisitionSettings.from_mapping(common, shared, blk.get("settings")),
            absorption=Absorption(a_sample, a_blank),
            name=key,
        )
    return Calibration(measurements=meas, files=files, instrument=str(doc.get("instrument", "") or ""),
                       operator=str(doc.get("operator", "") or ""), date=str(doc.get("date", "") or ""),
                       notes=str(doc.get("notes", "") or ""), options=dict(doc.get("options") or {}),
                       raw=doc, path=path)


def save_manifest(path: str | Path, doc: dict) -> None:
    """Write a manifest dictionary (as produced by the GUI) to YAML."""
    Path(path).write_text(yaml.safe_dump(doc, sort_keys=False, allow_unicode=True))


TEMPLATE = """\
# fluorcal calibration manifest
# --------------------------------------------------------------------------
# One entry per standard. EVERY standard needs FOUR files:
#   fluorescence: the solution (sample) AND the pure solvent (blank), recorded in the
#                 same cuvette with identical settings;
#   absorption:   the solution (sample) AND the pure solvent (blank), recorded in the
#                 same cuvette with identical spectrophotometer settings, from below the
#                 excitation wavelength to the end of the emission range.
# Paths are relative to this file. Settings under `common_settings` apply to
# every sample and blank; a standard's `settings` apply to its sample and its
# blank; `sample.settings` / `blank.settings` apply to one file only - if they
# differ between the sample and its blank, fluorcal refuses to continue.

instrument: "e.g. Horiba FluoroMax-4, R928P PMT, serial 1234"
operator: ""
date: ""
notes: ""

loader:                 # how to read the exported files
  wavelength_column: 0  # 0-based column index
  intensity_column: 1
  delimiter: auto       # auto | "," | "\\t" | ";" | null (whitespace)

absorption_loader:      # how to read the UV-Vis exports (same options as `loader`)
  wavelength_column: 0
  intensity_column: 1

common_settings:                 # all required (detector_voltage_V, temperature_C optional)
  excitation_slit_nm: 2.0        # may differ between standards: override under a
  integration_time_s: 0.5        #   standard's `settings` (its blank must match)
  n_scans: 2                     #
  emission_slit_nm: 2.0          # must be the same for all standards
  intensity_units: cps           # cps | counts | a.u.
  signal_mode: "S1/R1"           # raw, NOT instrument-corrected (not S1c)
  instrument_emission_correction: "off"   # optional to record; "on" is refused
  excitation_polariser: none
  emission_polariser: none
  detector_voltage_V: 950
  temperature_C: 23
  cuvette_path_mm: 10

standards:
{standards}
options:
  noise_model: poisson      # poisson | empirical
  grid_step_nm: null        # null = finest measured step
  normalise: min            # min | max | <wavelength in nm> | null
  smooth_window_nm: null    # e.g. 10 to smooth a noisy red edge; null = off
  max_linear_signal: 2.0e6  # warn above this (in file units); null = off
"""


def write_template(path: str | Path) -> Path:
    """Write a commented manifest template listing all six standards."""
    blocks = []
    for k in STANDARD_ORDER:
        s = get_standard(k)
        lo, hi = s.useful_range_nm
        blocks.append(
            f"  {k}:                     # {s.full_name} in {s.solvent}; "
            f"scan >= {lo - 10:g}-{hi + 10:g} nm\n"
            f"    absorption:                # scan >= {s.excitation_nm - 10:g}-{hi + 10:g} nm\n"
            f"      sample: data/{k}_absorption.csv\n"
            f"      blank: data/{k}_absorption_blank_{s.solvent}.csv\n"
            f"    settings:\n"
            f"      excitation_nm: {s.excitation_nm:g}\n"
            f"    sample:\n"
            f"      file: data/{k}_sample.csv\n"
            f"    blank:\n"
            f"      file: data/{k}_blank_{s.solvent}.csv\n"
        )
    path = Path(path)
    path.write_text(TEMPLATE.format(standards="\n".join(blocks)))
    return path
