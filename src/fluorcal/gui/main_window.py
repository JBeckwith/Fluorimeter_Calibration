"""Main window: (1) build a correction function, (2) correct a spectrum, (3) help."""

from __future__ import annotations

import html
import json
import traceback
from pathlib import Path

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.figure import Figure
from PyQt6.QtCore import QSettings, Qt
from PyQt6.QtWidgets import (
    QCheckBox, QComboBox, QDoubleSpinBox, QFileDialog, QFormLayout, QGridLayout, QGroupBox,
    QHBoxLayout, QLabel, QLineEdit, QMainWindow, QMessageBox, QPushButton, QScrollArea,
    QSpinBox, QSplitter, QTabWidget, QTextBrowser, QVBoxLayout, QWidget,
)

from .. import __version__
from ..correction import CorrectionFunction, apply_correction, build_correction_function
from ..io import read_spectrum
from ..manifest import load_manifest, save_manifest
from ..plotting import plot_corrected, plot_correction, plot_raw
from ..spectrum import AcquisitionSettings, Measurement
from ..standards import STANDARD_ORDER, get_standard
from ..validation import CalibrationError, Severity, ValidationReport

_LABELS = {"tryptophan": "Tryptophan", "alpha-NPO": "α-NPO", "TPB": "TPB",
           "coumarin153": "Coumarin 153", "DCM": "DCM", "LDS751": "LDS 751"}
_SEV_COLOUR = {Severity.ERROR: "#B00020", Severity.WARNING: "#B26A00", Severity.INFO: "#555555"}

_DOCS = Path(__file__).resolve().parents[3] / "docs"


class PlotTab(QWidget):
    def __init__(self):
        super().__init__()
        self.figure = Figure(figsize=(8, 7), constrained_layout=True)
        self.canvas = FigureCanvasQTAgg(self.figure)
        lay = QVBoxLayout(self)
        lay.addWidget(NavigationToolbar2QT(self.canvas, self))
        lay.addWidget(self.canvas)

    def redraw(self):
        self.canvas.draw_idle()


def _report_html(rep: ValidationReport, extra: str = "") -> str:
    rows = []
    for sev in (Severity.ERROR, Severity.WARNING, Severity.INFO):
        for i in rep.issues:
            if i.severity is sev:
                rows.append(f"<p style='color:{_SEV_COLOUR[sev]}'><b>{sev.name}</b> – "
                            f"<i>{html.escape(i.subject)}</i>: {html.escape(i.message)}</p>")
    if not rows:
        rows.append("<p style='color:#1B7F3B'><b>No issues found.</b></p>")
    return "".join(rows) + (f"<pre>{html.escape(extra)}</pre>" if extra else "")


class FileField(QWidget):
    """Line edit + browse button."""

    def __init__(self, parent_window, placeholder=""):
        super().__init__()
        self._win = parent_window
        self.edit = QLineEdit()
        self.edit.setPlaceholderText(placeholder)
        btn = QPushButton("…")
        btn.setFixedWidth(28)
        btn.clicked.connect(self._browse)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.edit)
        lay.addWidget(btn)

    def _browse(self):
        start = self._win.last_dir()
        path, _ = QFileDialog.getOpenFileName(self, "Select spectrum file", start,
                                              "Spectra (*.csv *.txt *.dat *.tsv *.asc);;All files (*)")
        if path:
            self.edit.setText(path)
            self._win.set_last_dir(str(Path(path).parent))

    def text(self) -> str:
        return self.edit.text().strip()

    def setText(self, t: str):
        self.edit.setText(t)


def _opt_float(edit: QLineEdit):
    t = edit.text().strip()
    if not t:
        return None
    return float(t)


class BuildTab(QWidget):
    def __init__(self, win: "MainWindow"):
        super().__init__()
        self.win = win
        self.cf: CorrectionFunction | None = None
        self.measurements: dict[str, Measurement] = {}

        controls = QWidget()
        cl = QVBoxLayout(controls)

        # --- run information
        g = QGroupBox("Run information")
        f = QFormLayout(g)
        self.instrument = QLineEdit()
        self.instrument.setPlaceholderText("e.g. Horiba FluoroMax-4, R928P, serial …")
        self.operator, self.date, self.notes = QLineEdit(), QLineEdit(), QLineEdit()
        f.addRow("Instrument", self.instrument)
        f.addRow("Operator", self.operator)
        f.addRow("Date", self.date)
        f.addRow("Notes", self.notes)
        cl.addWidget(g)

        # --- common acquisition settings
        g = QGroupBox("Acquisition settings (identical for every standard AND every blank)")
        f = QFormLayout(g)
        self.ex_slit = self._dspin(2.0, 0.1, 30, " nm")
        self.em_slit = self._dspin(2.0, 0.1, 30, " nm")
        self.int_time = self._dspin(0.5, 0.001, 100, " s", 3)
        self.n_scans = QSpinBox()
        self.n_scans.setRange(1, 1000)
        self.units = QComboBox()
        self.units.addItems(["cps", "counts", "a.u."])
        self.signal_mode = QLineEdit("S1/R1")
        self.inst_corr = QComboBox()
        self.inst_corr.addItems(["off", "on"])
        self.ex_pol, self.em_pol = QComboBox(), QComboBox()
        for c in (self.ex_pol, self.em_pol):
            c.addItems(["none", "0", "90", "54.7"])
            c.setEditable(True)
        self.voltage, self.temp = QLineEdit(), QLineEdit("23")
        self.voltage.setPlaceholderText("optional")
        f.addRow("Excitation bandpass", self.ex_slit)
        f.addRow("Emission bandpass", self.em_slit)
        f.addRow("Integration time / point", self.int_time)
        f.addRow("Number of scans", self.n_scans)
        f.addRow("Intensity units", self.units)
        f.addRow("Signal channel (uncorrected)", self.signal_mode)
        f.addRow("Instrument emission correction", self.inst_corr)
        f.addRow("Excitation polariser", self.ex_pol)
        f.addRow("Emission polariser", self.em_pol)
        f.addRow("Detector voltage (V)", self.voltage)
        f.addRow("Temperature (°C)", self.temp)
        cl.addWidget(g)

        # --- file reading
        g = QGroupBox("File columns (0-based)")
        h = QHBoxLayout(g)
        self.wl_col, self.int_col = QSpinBox(), QSpinBox()
        self.int_col.setValue(1)
        h.addWidget(QLabel("Wavelength column"))
        h.addWidget(self.wl_col)
        h.addWidget(QLabel("Intensity column"))
        h.addWidget(self.int_col)
        h.addStretch()
        cl.addWidget(g)

        # --- standards
        g = QGroupBox("Standards: each needs a sample spectrum AND a solvent blank")
        grid = QGridLayout(g)
        for c, t in enumerate(["Standard", "Solvent", "λex / nm", "OD at λex", "Sample file",
                               "Blank (solvent) file", "Blank recorded\nwith identical\nsettings"]):
            lab = QLabel(f"<b>{t}</b>")
            grid.addWidget(lab, 0, c)
        self.rows: dict[str, dict] = {}
        for r, k in enumerate(STANDARD_ORDER, start=1):
            s = get_standard(k)
            lo, hi = s.useful_range_nm
            name = QLabel(_LABELS[k])
            name.setToolTip(f"{s.full_name}\nScan at least {lo - 10:g}–{hi + 10:g} nm\nCAS {s.cas}")
            ex = self._dspin(s.excitation_nm, 200, 900, "", 1)
            od = QLineEdit()
            od.setPlaceholderText("0.04")
            od.setMaximumWidth(60)
            smp = FileField(win, f"{k} in {s.solvent}")
            blk = FileField(win, f"{s.solvent} only")
            same = QCheckBox()
            same.setToolTip("Tick to confirm the blank was recorded with exactly the same settings "
                            "(excitation, slits, integration, scans, detector, range, step).")
            grid.addWidget(name, r, 0)
            grid.addWidget(QLabel(s.solvent), r, 1)
            grid.addWidget(ex, r, 2)
            grid.addWidget(od, r, 3)
            grid.addWidget(smp, r, 4)
            grid.addWidget(blk, r, 5)
            grid.addWidget(same, r, 6, alignment=Qt.AlignmentFlag.AlignCenter)
            self.rows[k] = dict(ex=ex, od=od, sample=smp, blank=blk, same=same)
        grid.setColumnStretch(4, 1)
        grid.setColumnStretch(5, 1)
        cl.addWidget(g)

        # --- options
        g = QGroupBox("Options")
        f = QFormLayout(g)
        self.noise = QComboBox()
        self.noise.addItems(["poisson", "empirical"])
        self.noise.setToolTip("poisson: photon-counting weights (paper). empirical: estimated from data scatter.")
        self.norm = QComboBox()
        self.norm.addItems(["min", "max"])
        self.norm.setEditable(True)
        self.norm.setToolTip("'min' = CF is 1 where the instrument is most sensitive; or type a wavelength.")
        self.smooth = self._dspin(0, 0, 100, " nm (0 = off)", 0)
        self.max_lin = QLineEdit("")
        self.max_lin.setPlaceholderText("e.g. 2e6 (optional)")
        f.addRow("Noise model", self.noise)
        f.addRow("Normalise CF at", self.norm)
        f.addRow("Smooth final CF", self.smooth)
        f.addRow("Detector linear limit", self.max_lin)
        cl.addWidget(g)

        # --- buttons
        h = QHBoxLayout()
        for text, slot in (("Load manifest…", self.load_manifest), ("Save manifest…", self.save_manifest),
                           ("Check data", self.check), ("Build correction function", self.build),
                           ("Save results…", self.save_results)):
            b = QPushButton(text)
            b.clicked.connect(slot)
            h.addWidget(b)
            if text.startswith("Build"):
                b.setStyleSheet("font-weight: bold")
        cl.addLayout(h)
        cl.addStretch()

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(controls)

        self.out_tabs = QTabWidget()
        self.raw_plot, self.cf_plot = PlotTab(), PlotTab()
        self.report = QTextBrowser()
        self.out_tabs.addTab(self.report, "Report")
        self.out_tabs.addTab(self.raw_plot, "Raw spectra")
        self.out_tabs.addTab(self.cf_plot, "Correction function")

        split = QSplitter()
        split.addWidget(scroll)
        split.addWidget(self.out_tabs)
        split.setSizes([760, 700])
        lay = QVBoxLayout(self)
        lay.addWidget(split)

    # ----------------------------------------------------------------------------------
    @staticmethod
    def _dspin(val, lo, hi, suffix="", dec=2):
        s = QDoubleSpinBox()
        s.setRange(lo, hi)
        s.setDecimals(dec)
        s.setValue(val)
        s.setSuffix(suffix)
        return s

    def common_settings(self) -> dict:
        d = dict(excitation_slit_nm=self.ex_slit.value(), emission_slit_nm=self.em_slit.value(),
                 integration_time_s=self.int_time.value(), n_scans=self.n_scans.value(),
                 intensity_units=self.units.currentText(), signal_mode=self.signal_mode.text().strip(),
                 instrument_emission_correction=self.inst_corr.currentText(),
                 excitation_polariser=self.ex_pol.currentText(), emission_polariser=self.em_pol.currentText(),
                 detector_voltage_V=_opt_float(self.voltage), temperature_C=_opt_float(self.temp))
        return {k: v for k, v in d.items() if v not in (None, "")}

    def options(self) -> dict:
        norm = self.norm.currentText().strip()
        try:
            norm = float(norm)
        except ValueError:
            pass
        return dict(noise_model=self.noise.currentText(), normalise=norm,
                    smooth_window_nm=self.smooth.value() or None,
                    max_linear_signal=_opt_float(self.max_lin))

    def manifest_dict(self) -> dict:
        stds = {}
        for k, r in self.rows.items():
            if not (r["sample"].text() or r["blank"].text()):
                continue
            ex = {"excitation_nm": r["ex"].value()}
            entry = {"sample": {"file": r["sample"].text(), "settings": dict(ex)},
                     "blank": {"file": r["blank"].text(),
                               "settings": dict(ex) if r["same"].isChecked() else {}}}
            od = _opt_float(r["od"])
            if od is not None:
                entry = {"absorbance_at_excitation": od, **entry}
            stds[k] = entry
        return {"instrument": self.instrument.text(), "operator": self.operator.text(),
                "date": self.date.text(), "notes": self.notes.text(),
                "loader": {"wavelength_column": self.wl_col.value(), "intensity_column": self.int_col.value()},
                "common_settings": self.common_settings(), "standards": stds, "options": self.options()}

    def collect(self) -> dict[str, Measurement] | None:
        """Read every file; returns None (after telling the user) if something is missing."""
        missing, unconfirmed = [], []
        for k, r in self.rows.items():
            if not r["sample"].text():
                missing.append(f"{_LABELS[k]}: sample file")
            if not r["blank"].text():
                missing.append(f"{_LABELS[k]}: blank file")
            if not r["same"].isChecked():
                unconfirmed.append(_LABELS[k])
        if missing:
            QMessageBox.warning(self, "Missing spectra",
                                "Every standard needs both its spectrum and a solvent blank:\n\n• "
                                + "\n• ".join(missing))
            return None
        if unconfirmed:
            QMessageBox.warning(self, "Blank settings not confirmed",
                                "Confirm (tick the box) that each blank was recorded with exactly the same "
                                "settings as its sample. If it was not, re-measure the blank.\n\nNot confirmed: "
                                + ", ".join(unconfirmed))
            return None
        common = self.common_settings()
        load = dict(wavelength_column=self.wl_col.value(), intensity_column=self.int_col.value())
        meas = {}
        for k, r in self.rows.items():
            s = AcquisitionSettings({**common, "excitation_nm": r["ex"].value()})
            meas[k] = Measurement(sample=read_spectrum(r["sample"].text(), **load),
                                  blank=read_spectrum(r["blank"].text(), **load),
                                  sample_settings=s, blank_settings=AcquisitionSettings(dict(s.values)),
                                  absorbance_at_excitation=_opt_float(r["od"]), name=k)
        return meas

    def _guard(self, fn):
        try:
            return fn()
        except CalibrationError as exc:
            self.report.setHtml("<h3>Correction function NOT built – fix the errors</h3>" + _report_html(exc.report))
            self.out_tabs.setCurrentWidget(self.report)
        except Exception as exc:  # show any reading error to the user rather than crash
            QMessageBox.critical(self, "Error", f"{exc}\n\n{traceback.format_exc(limit=3)}")
        return None

    def check(self):
        def go():
            from ..validation import validate_standard_set
            meas = self.collect()
            if meas is None:
                return
            self.measurements = meas
            rep = validate_standard_set(meas, max_linear_signal=self.options()["max_linear_signal"])
            self.report.setHtml("<h3>Data check</h3>" + _report_html(rep))
            plot_raw(meas, self.raw_plot.figure)
            self.raw_plot.redraw()
        self._guard(go)

    def build(self):
        def go():
            meas = self.collect()
            if meas is None:
                return
            self.measurements = meas
            plot_raw(meas, self.raw_plot.figure)
            self.raw_plot.redraw()
            self.cf = build_correction_function(meas, instrument=self.instrument.text(), **self.options())
            self.report.setHtml("<h3>Correction function built</h3>" + _report_html(self.cf.report, self.cf.summary()))
            plot_correction(self.cf, self.cf_plot.figure)
            self.cf_plot.redraw()
            self.out_tabs.setCurrentWidget(self.cf_plot)
            self.win.apply_tab.set_cf(self.cf, "(just built)")
        self._guard(go)

    def save_results(self):
        if self.cf is None:
            QMessageBox.information(self, "Nothing to save", "Build the correction function first.")
            return
        d = QFileDialog.getExistingDirectory(self, "Folder for results", self.win.last_dir())
        if not d:
            return
        out = Path(d)
        self.cf.save(out / "correction_function.csv")
        rep = self.cf.report_dict()
        rep.update(operator=self.operator.text(), date=self.date.text(), notes=self.notes.text(),
                   manifest=self.manifest_dict())
        (out / "calibration_report.json").write_text(json.dumps(rep, indent=2, default=str))
        save_manifest(out / "calibration.yaml", self.manifest_dict())
        self.raw_plot.figure.savefig(out / "raw_spectra.png", dpi=150)
        self.cf_plot.figure.savefig(out / "correction_function.png", dpi=150)
        QMessageBox.information(self, "Saved", f"Saved correction_function.csv, calibration_report.json, "
                                f"calibration.yaml and figures to\n{out}")

    def save_manifest(self):
        path, _ = QFileDialog.getSaveFileName(self, "Save manifest", self.win.last_dir() + "/calibration.yaml",
                                              "YAML (*.yaml *.yml)")
        if path:
            save_manifest(path, self.manifest_dict())

    def load_manifest(self):
        path, _ = QFileDialog.getOpenFileName(self, "Load manifest", self.win.last_dir(), "YAML (*.yaml *.yml)")
        if path:
            self._guard(lambda: self.populate_from_manifest(path))

    def populate_from_manifest(self, path):
        cal = load_manifest(path)  # validates that every file and blank is there
        doc = cal.raw
        self.win.set_last_dir(str(Path(path).parent))
        self.instrument.setText(cal.instrument)
        self.operator.setText(cal.operator)
        self.date.setText(cal.date)
        self.notes.setText(cal.notes)
        cs = doc.get("common_settings") or {}
        for key, w in (("excitation_slit_nm", self.ex_slit), ("emission_slit_nm", self.em_slit),
                       ("integration_time_s", self.int_time)):
            if key in cs:
                w.setValue(float(cs[key]))
        if "n_scans" in cs:
            self.n_scans.setValue(int(cs["n_scans"]))
        for key, w in (("intensity_units", self.units), ("instrument_emission_correction", self.inst_corr),
                       ("excitation_polariser", self.ex_pol), ("emission_polariser", self.em_pol)):
            if key in cs:
                v = cs[key]
                v = ("on" if v else "off") if isinstance(v, bool) else str(v)
                if w.findText(v) < 0:
                    w.addItem(v)
                w.setCurrentText(v)
        self.signal_mode.setText(str(cs.get("signal_mode", "")))
        self.voltage.setText("" if cs.get("detector_voltage_V") is None else str(cs["detector_voltage_V"]))
        self.temp.setText("" if cs.get("temperature_C") is None else str(cs["temperature_C"]))
        ld = doc.get("loader") or {}
        self.wl_col.setValue(int(ld.get("wavelength_column", 0)))
        self.int_col.setValue(int(ld.get("intensity_column", 1)))
        base = Path(path).parent
        notes = []
        for k, r in self.rows.items():
            m = cal.measurements.get(k)
            entry = next((e for n, e in (doc.get("standards") or {}).items() if get_standard(n).key == k), None)
            if m is None or entry is None:
                for w in ("sample", "blank"):
                    r[w].setText("")
                r["same"].setChecked(False)
                continue
            for w in ("sample", "blank"):
                f = entry[w]["file"] if isinstance(entry[w], dict) else entry[w]
                p = Path(f).expanduser()
                r[w].setText(str(p if p.is_absolute() else (base / p)))
            if m.sample_settings.excitation_nm is not None:
                r["ex"].setValue(m.sample_settings.excitation_nm)
            r["od"].setText("" if m.absorbance_at_excitation is None else str(m.absorbance_at_excitation))
            diffs = m.settings_differences()
            r["same"].setChecked(not diffs)
            if diffs:
                notes.append(f"{_LABELS[k]}: " + "; ".join(diffs))
        opts = cal.options
        if "noise_model" in opts:
            self.noise.setCurrentText(str(opts["noise_model"]))
        if opts.get("normalise") is not None:
            self.norm.setCurrentText(str(opts["normalise"]))
        self.smooth.setValue(float(opts.get("smooth_window_nm") or 0))
        self.max_lin.setText("" if opts.get("max_linear_signal") is None else str(opts["max_linear_signal"]))
        msg = f"<p>Loaded <code>{html.escape(str(path))}</code>.</p>"
        if notes:
            msg += ("<p style='color:#B00020'><b>In this manifest the following blanks were NOT recorded with "
                    "the same settings as their samples; their boxes are left unticked:</b><br>"
                    + "<br>".join(html.escape(n) for n in notes) + "</p>")
        self.report.setHtml(msg)


class ApplyTab(QWidget):
    def __init__(self, win: "MainWindow"):
        super().__init__()
        self.win = win
        self.cf: CorrectionFunction | None = None
        self.result = None

        controls = QWidget()
        f = QFormLayout(controls)
        self.cf_file = FileField(win, "correction_function.csv")
        load_cf = QPushButton("Load")
        load_cf.clicked.connect(self.load_cf)
        h = QHBoxLayout()
        h.addWidget(self.cf_file)
        h.addWidget(load_cf)
        self.cf_label = QLabel("No correction function loaded.")
        self.sample, self.blank = FileField(win, "fluorescence spectrum"), FileField(win, "solvent blank")
        self.ex = QDoubleSpinBox()
        self.ex.setRange(200, 1000)
        self.ex.setValue(400)
        self.ex.setSuffix(" nm")
        self.em_slit = QDoubleSpinBox()
        self.em_slit.setRange(0, 30)
        self.em_slit.setValue(2.0)
        self.em_slit.setSuffix(" nm")
        self.signal_mode = QLineEdit("S1/R1")
        self.same = QCheckBox("Blank recorded with identical settings (same λex, slits, integration, range, step)")
        self.crop = QCheckBox("Drop points outside the correction function's range")
        self.wn = QCheckBox("Plot against wavenumber")
        self.wn.toggled.connect(self.replot)
        self.wl_col, self.int_col = QSpinBox(), QSpinBox()
        self.int_col.setValue(1)
        cols = QHBoxLayout()
        cols.addWidget(QLabel("λ column"))
        cols.addWidget(self.wl_col)
        cols.addWidget(QLabel("I column"))
        cols.addWidget(self.int_col)
        cols.addStretch()
        f.addRow("Correction function", h)
        f.addRow("", self.cf_label)
        f.addRow("Sample spectrum", self.sample)
        f.addRow("Solvent blank", self.blank)
        f.addRow("File columns", cols)
        f.addRow("Excitation wavelength", self.ex)
        f.addRow("Emission bandpass", self.em_slit)
        f.addRow("Signal channel", self.signal_mode)
        f.addRow(self.same)
        f.addRow(self.crop)
        f.addRow(self.wn)
        b1, b2 = QPushButton("Correct spectrum"), QPushButton("Save corrected spectrum…")
        b1.setStyleSheet("font-weight: bold")
        b1.clicked.connect(self.correct)
        b2.clicked.connect(self.save)
        hb = QHBoxLayout()
        hb.addWidget(b1)
        hb.addWidget(b2)
        f.addRow(hb)
        self.report = QTextBrowser()
        f.addRow(self.report)

        self.plot = PlotTab()
        split = QSplitter()
        split.addWidget(controls)
        split.addWidget(self.plot)
        split.setSizes([600, 800])
        QVBoxLayout(self).addWidget(split)

    def set_cf(self, cf: CorrectionFunction, label: str):
        self.cf = cf
        lo, hi = cf.range
        st = ", ".join(f"{k}={v}" for k, v in cf.settings.items()) or "no settings recorded"
        self.cf_label.setText(f"Loaded {label}: {lo:g}–{hi:g} nm ({st})")
        if "emission_slit_nm" in cf.settings:
            self.em_slit.setValue(float(cf.settings["emission_slit_nm"]))
        if "signal_mode" in cf.settings:
            self.signal_mode.setText(str(cf.settings["signal_mode"]))

    def load_cf(self):
        try:
            self.set_cf(CorrectionFunction.load(self.cf_file.text()), Path(self.cf_file.text()).name)
        except Exception as exc:
            QMessageBox.critical(self, "Error", str(exc))

    def correct(self):
        if self.cf is None:
            QMessageBox.information(self, "No correction function", "Load or build a correction function first.")
            return
        if not (self.sample.text() and self.blank.text()):
            QMessageBox.warning(self, "Blank required", "Select both the sample spectrum and its solvent blank.")
            return
        if not self.same.isChecked():
            QMessageBox.warning(self, "Blank settings not confirmed",
                                "Confirm that the blank was recorded with exactly the same settings as the sample.")
            return
        try:
            load = dict(wavelength_column=self.wl_col.value(), intensity_column=self.int_col.value())
            s = {"excitation_nm": self.ex.value(), "emission_slit_nm": self.em_slit.value(),
                 "signal_mode": self.signal_mode.text().strip()}
            m = Measurement(read_spectrum(self.sample.text(), **load), read_spectrum(self.blank.text(), **load),
                            AcquisitionSettings(s), AcquisitionSettings(dict(s)), name=Path(self.sample.text()).stem)
            self.result = apply_correction(m, self.cf, crop=self.crop.isChecked())
            self.report.setHtml(_report_html(self.result.report))
            self.replot()
        except CalibrationError as exc:
            self.result = None
            self.report.setHtml("<h3>Not corrected</h3>" + _report_html(exc.report))
        except Exception as exc:
            QMessageBox.critical(self, "Error", f"{exc}\n\n{traceback.format_exc(limit=3)}")

    def replot(self):
        if self.result is not None:
            plot_corrected(self.result, self.plot.figure, wavenumber=self.wn.isChecked())
            self.plot.redraw()

    def save(self):
        if self.result is None:
            return
        default = str(Path(self.sample.text()).with_name(Path(self.sample.text()).stem + "_corrected.csv"))
        path, _ = QFileDialog.getSaveFileName(self, "Save corrected spectrum", default, "CSV (*.csv)")
        if path:
            self.result.save(path)
            self.plot.figure.savefig(Path(path).with_suffix(".png"), dpi=150)


class HelpTab(QTextBrowser):
    def __init__(self):
        super().__init__()
        self.setOpenExternalLinks(True)
        parts = []
        for name in ("MEASUREMENT_PROTOCOL.md", "USER_GUIDE.md"):
            p = _DOCS / name
            if p.exists():
                parts.append(p.read_text())
        self.setMarkdown("\n\n---\n\n".join(parts) if parts else
                         "The measurement protocol and user guide are in the `docs/` folder of the "
                         "fluorcal repository.")


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(f"fluorcal {__version__} – fluorimeter emission correction")
        self.resize(1500, 950)
        self._settings = QSettings("fluorcal", "fluorcal")
        self.build_tab = BuildTab(self)
        self.apply_tab = ApplyTab(self)
        tabs = QTabWidget()
        tabs.addTab(self.build_tab, "1. Build correction function")
        tabs.addTab(self.apply_tab, "2. Correct a spectrum")
        tabs.addTab(HelpTab(), "Help: measuring && using")
        self.setCentralWidget(tabs)

    def last_dir(self) -> str:
        return str(self._settings.value("last_dir", str(Path.home())))

    def set_last_dir(self, d: str) -> None:
        self._settings.setValue("last_dir", d)
