"""The calibration manifest: one YAML file describing a full calibration run.

A manifest lists, for each standard, the sample file and the blank file and the
settings each was recorded with. It is what the command-line tool reads and what
the GUI saves, so a calibration can always be re-run and audited later.
See ``write_template`` for the layout.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

from .io import read_spectrum
from .spectrum import AcquisitionSettings, Measurement
from .standards import STANDARD_ORDER, get_standard

__all__ = ["Calibration", "load_manifest", "save_manifest", "write_template"]


@dataclass
class Calibration:
    """Everything a manifest describes, with the spectra loaded."""

    measurements: dict[str, Measurement]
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


def load_manifest(path: str | Path) -> Calibration:
    """Load a manifest YAML and the spectra it points to (relative paths are relative
    to the manifest's folder)."""
    path = Path(path)
    doc = yaml.safe_load(path.read_text()) or {}
    base = path.parent
    loader = dict(doc.get("loader") or {})
    common = dict(doc.get("common_settings") or {})
    stds = doc.get("standards") or {}
    if not isinstance(stds, dict):
        raise ValueError(f"{path}: 'standards' must be a mapping of standard name -> entry")
    meas: dict[str, Measurement] = {}
    for name, entry in stds.items():
        key = get_standard(name).key
        entry = entry or {}
        smp, blk = entry.get("sample") or {}, entry.get("blank")
        if isinstance(smp, str):
            smp = {"file": smp}
        if isinstance(blk, str):
            blk = {"file": blk}
        if not smp.get("file"):
            raise ValueError(f"{path}: standard '{name}' has no sample file")
        if not blk or not blk.get("file"):
            from .spectrum import MissingBlankError
            raise MissingBlankError(
                f"{path}: standard '{name}' has no blank file. Every standard must have a "
                "solvent blank recorded with identical settings.")
        shared = dict(entry.get("settings") or {})
        s_load = {**loader, **(smp.get("loader") or {})}
        b_load = {**loader, **(blk.get("loader") or {})}
        files = {}
        for role, e, ld in (("sample", smp, s_load), ("blank", blk, b_load)):
            fp = _resolve(base, e["file"])
            if not fp.is_file():
                raise FileNotFoundError(f"{path}: standard '{name}': {role} file not found: {fp}")
            files[role] = read_spectrum(fp, **ld)
        meas[key] = Measurement(
            sample=files["sample"],
            blank=files["blank"],
            sample_settings=AcquisitionSettings.from_mapping(common, shared, smp.get("settings")),
            blank_settings=AcquisitionSettings.from_mapping(common, shared, blk.get("settings")),
            absorbance_at_excitation=entry.get("absorbance_at_excitation"),
            name=key,
        )
    return Calibration(measurements=meas, instrument=str(doc.get("instrument", "") or ""),
                       operator=str(doc.get("operator", "") or ""), date=str(doc.get("date", "") or ""),
                       notes=str(doc.get("notes", "") or ""), options=dict(doc.get("options") or {}),
                       raw=doc, path=path)


def save_manifest(path: str | Path, doc: dict) -> None:
    """Write a manifest dictionary (as produced by the GUI) to YAML."""
    Path(path).write_text(yaml.safe_dump(doc, sort_keys=False, allow_unicode=True))


TEMPLATE = """\
# fluorcal calibration manifest
# --------------------------------------------------------------------------
# One entry per standard. EVERY standard needs a sample file AND a blank file
# (pure solvent, same cuvette type, recorded with identical settings).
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

common_settings:
  excitation_slit_nm: 2.0
  emission_slit_nm: 2.0          # must be the same for all standards
  integration_time_s: 0.5
  n_scans: 2
  intensity_units: cps           # cps | counts | a.u.
  signal_mode: "S1/R1"           # raw, NOT instrument-corrected (not S1c)
  instrument_emission_correction: "off"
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
            f"    absorbance_at_excitation: 0.04\n"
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
