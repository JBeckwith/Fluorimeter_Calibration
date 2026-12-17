"""Reading spectra and writing correction functions.

The reader is deliberately generic so it copes with the exports of most fluorimeter
software (Horiba FluorEssence, Agilent Cary Eclipse, Edinburgh Fluoracle, PTI
FelixGX, Jasco, ...): a text/CSV file in which some lines are numeric rows of columns.
Header lines, footer blocks and anything else non-numeric are skipped; the
delimiter (comma, tab, semicolon or whitespace) is detected automatically. Choose
the wavelength and intensity columns with ``wavelength_column`` / ``intensity_column``
(0-based) when a file holds several column pairs (e.g. Cary Eclipse multi-scan CSVs).
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

import numpy as np

from .spectrum import Absorption, Measurement, Spectrum

__all__ = ["read_spectrum", "read_measurement", "write_spectrum", "read_correction_function",
           "corrected_name"]

_NUM = re.compile(r"^[+-]?(\d+(\.\d*)?|\.\d+)([eE][+-]?\d+)?$")


def _split(line: str, delimiter: str | None) -> list[str]:
    if delimiter is None:
        return line.split()
    return [t.strip() for t in line.split(delimiter)]


def _detect_delimiter(lines: list[str]) -> str | None:
    """The first of tab, comma, semicolon that splits most lines into >= 2 numbers;
    ``None`` (whitespace) otherwise."""
    for d in ("\t", ",", ";"):
        n_ok = sum(1 for ln in lines if _numeric_prefix(_split(ln, d)) >= 2)
        if n_ok >= max(3, len(lines) // 2):
            return d
    return None


def _numeric_prefix(tokens: list[str]) -> int:
    n = 0
    for t in tokens:
        if _NUM.match(t):
            n += 1
        elif t == "":
            n += 1  # empty cell (e.g. trailing comma, ragged Cary columns)
        else:
            break
    return n


def read_spectrum(path: str | Path, wavelength_column: int = 0, intensity_column: int = 1,
                  delimiter: str | None = "auto", wavelength_unit: str = "nm",
                  encoding: str = "utf-8") -> Spectrum:
    """Read a two-column (or multi-column) text file into a :class:`Spectrum`.

    Parameters
    ----------
    path
        File to read.
    wavelength_column, intensity_column
        0-based column indices.
    delimiter
        ``"auto"`` (default), ``None`` for whitespace, or an explicit character.
    wavelength_unit
        ``"nm"`` (default) or ``"cm-1"`` if the x column is in wavenumbers. Wavenumber
        intensities are converted to the wavelength representation (I_lambda ∝
        I_nu / lambda^2) so that the returned spectrum is per unit wavelength.
    """
    path = Path(path)
    with open(path, encoding=encoding, errors="replace") as fh:
        lines = [ln.rstrip("\r\n") for ln in fh if ln.strip()]
    if not lines:
        raise ValueError(f"{path}: file is empty")
    delim = _detect_delimiter(lines) if delimiter == "auto" else delimiter
    need = max(wavelength_column, intensity_column) + 1
    x, y = [], []
    for ln in lines:
        toks = _split(ln, delim)
        if len(toks) < need:
            continue
        a, b = toks[wavelength_column], toks[intensity_column]
        if _NUM.match(a) and _NUM.match(b):
            x.append(float(a))
            y.append(float(b))
    if len(x) < 3:
        raise ValueError(
            f"{path}: found fewer than 3 numeric rows in columns {wavelength_column} and "
            f"{intensity_column} (delimiter {delim!r}). Check the column indices."
        )
    x, y = np.asarray(x), np.asarray(y)
    if wavelength_unit in ("cm-1", "cm^-1", "wavenumber"):
        y = y * x**2  # I_lambda ∝ I_nu * nu^2  (|d nu / d lambda| = 1e7 / lambda^2)
        x = 1e7 / x
    elif wavelength_unit != "nm":
        raise ValueError(f"wavelength_unit must be 'nm' or 'cm-1', not {wavelength_unit!r}")
    # A file may hold repeated scans one after another: if the wavelength axis turns
    # back, keep only the first scan.
    direction = np.sign(x[1] - x[0]) or 1.0
    restart = np.flatnonzero(np.diff(x) * direction < 0)
    if restart.size:
        x, y = x[: restart[0] + 1], y[: restart[0] + 1]
    return Spectrum(x, y, source=path.name)


def read_measurement(sample, blank, settings, *, abs_sample=None, abs_blank=None,
                     loader: dict | None = None, absorption_loader: dict | None = None,
                     name: str = "") -> Measurement:
    """Read a fluorescence spectrum and its solvent blank, recorded with the same
    ``settings``, plus (optionally) the absorption spectra of the solution and the solvent.

    ``loader`` / ``absorption_loader`` are keyword arguments for :func:`read_spectrum`.
    A solution's absorption spectrum without the solvent's raises
    :class:`~fluorcal.spectrum.MissingAbsorptionError`.
    """
    loader, absorption_loader = loader or {}, absorption_loader or {}
    absorption = None
    if abs_sample or abs_blank:
        if not abs_sample:
            raise ValueError("A solvent absorption spectrum was given without the solution's.")
        absorption = Absorption(read_spectrum(abs_sample, **absorption_loader),
                                read_spectrum(abs_blank, **absorption_loader) if abs_blank else None)
    return Measurement.recorded_identically(read_spectrum(sample, **loader), read_spectrum(blank, **loader),
                                            settings, absorption=absorption, name=name)


def corrected_name(sample_path) -> Path:
    """Default file for a corrected spectrum: ``<sample>_corrected.csv`` next to the sample."""
    p = Path(sample_path)
    return p.with_name(f"{p.stem}_corrected.csv")


def write_spectrum(path: str | Path, columns: dict[str, np.ndarray], header: list[str] | None = None) -> None:
    """Write columns to a CSV file, with ``#`` comment lines first."""
    path = Path(path)
    names = list(columns)
    data = np.column_stack([np.asarray(columns[n], dtype=float) for n in names])
    with open(path, "w", newline="") as fh:
        for h in header or []:
            fh.write(f"# {h}\n")
        w = csv.writer(fh)
        w.writerow(names)
        for row in data:
            w.writerow(["" if np.isnan(v) else f"{v:.8g}" for v in row])


def read_correction_function(path: str | Path):
    """Read a correction-function CSV written by this package (or any 2-column file).

    Returns ``(wavelength, cf, cf_sigma, n_standards, metadata)``; ``cf_sigma`` and
    ``n_standards`` are ``None`` if the file lacks those columns. ``metadata`` holds
    ``key: value`` pairs found in the ``#`` header lines.
    """
    path = Path(path)
    meta: dict[str, str] = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        lines = fh.read().splitlines()
    names = None
    for ln in lines:
        if ln.startswith("#"):
            body = ln.lstrip("#").strip()
            if ":" in body:
                k, v = body.split(":", 1)
                meta[k.strip()] = v.strip()
        elif ln.strip() and not _NUM.match(ln.split(",")[0].strip()) and names is None:
            names = [t.strip() for t in ln.split(",")]
    if names and "correction_factor" in names and "wavelength_nm" in names:
        rows = [r for r in csv.reader(ln for ln in lines if ln.strip() and not ln.startswith("#"))][1:]

        def col(name):
            i = names.index(name)
            return np.array([float(r[i]) if r[i].strip() else np.nan for r in rows])

        def optional(name):
            return col(name)[order] if name in names else None

        wl, cf = col("wavelength_nm"), col("correction_factor")
        order = np.argsort(wl)
        return wl[order], cf[order], optional("uncertainty"), optional("n_standards"), meta
    sp = read_spectrum(path)
    return sp.wavelength, sp.intensity, None, None, meta
