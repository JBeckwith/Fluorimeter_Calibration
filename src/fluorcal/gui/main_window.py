"""Main window: (1) build a correction function, (2) correct a spectrum, (3) help."""

from __future__ import annotations

import html
import json
import traceback
from pathlib import Path

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.figure import Figure
from PyQt6.QtCore import QSettings, Qt, pyqtSignal
from PyQt6.QtGui import QDoubleValidator
from PyQt6.QtWidgets import (
    QCheckBox, QComboBox, QDoubleSpinBox, QFileDialog, QFormLayout, QGridLayout, QGroupBox,
    QHBoxLayout, QLabel, QLineEdit, QMainWindow, QMenu, QMessageBox, QPushButton, QScrollArea,
    QSizePolicy, QSpinBox, QSplitter, QStyle, QStyleOptionButton, QTabWidget, QTextBrowser, QToolButton,
    QVBoxLayout, QWidget,
)

from .. import __version__
from ..correction import CorrectionFunction, apply_correction, build_correction_function
from ..io import read_spectrum
from ..manifest import load_manifest, save_manifest
from ..plotting import plot_corrected, plot_correction, plot_raw
from ..spectrum import Absorption, Measurement
from ..standards import STANDARD_ORDER, get_standard
from ..validation import CalibrationError, Severity, ValidationReport, validate_standard_set

_SEV_COLOUR = {Severity.ERROR: "#B00020", Severity.WARNING: "#B26A00", Severity.INFO: "#555555"}

#: Settings entered per standard (they may differ between standards): (key, column heading).
_PER_STANDARD = (("excitation_nm", "λex\n/ nm"), ("excitation_slit_nm", "Ex. band-\npass / nm"),
                 ("integration_time_s", "Integr.\ntime / s"), ("n_scans", "Scans"))

#: The four files every standard needs: (row key, column heading).
_FILE_ROLES = (("sample", "Fluorescence:\nsolution"), ("blank", "Fluorescence:\nsolvent blank"),
               ("abs_sample", "Absorption:\nsolution"), ("abs_blank", "Absorption:\nsolvent blank"))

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


class FileField(QPushButton):
    """A compact file chooser: shows the file name (full path on hover). Click to browse,
    drop a file on it, or right-click to clear. Emits ``changed(path)``."""

    changed = pyqtSignal(str)
    _STYLE = "text-align: left; padding: 2px 6px;"

    def __init__(self, parent_window, placeholder="Choose…"):
        super().__init__()
        self._win, self._path, self._placeholder = parent_window, "", placeholder
        self.setAcceptDrops(True)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.setMinimumWidth(90)
        self.clicked.connect(self._browse)
        self.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.customContextMenuRequested.connect(self._menu)
        self.set_path("")

    def path(self) -> str:
        return self._path

    def set_path(self, path: str) -> None:
        self._path = (path or "").strip()
        if self._path:
            self.setToolTip(self._path)
            self.setStyleSheet(self._STYLE)
        else:
            self.setToolTip("Click to choose a file, or drop one here")
            self.setStyleSheet(self._STYLE + " color: #888; font-style: italic;")
        self._update_label()
        self.changed.emit(self._path)

    def _update_label(self):
        """The file name, shortened in the middle to fit (the start and the end of a name
        are what tell files apart)."""
        if not self._path:
            self.setText(self._placeholder)
            return
        opt = QStyleOptionButton()
        self.initStyleOption(opt)
        avail = self.style().subElementRect(QStyle.SubElement.SE_PushButtonContents, opt, self).width()
        avail = max(avail, 40)  # the content area already excludes border and padding
        self.setText(self.fontMetrics().elidedText(Path(self._path).name, Qt.TextElideMode.ElideMiddle, avail))

    def resizeEvent(self, ev):
        super().resizeEvent(ev)
        self._update_label()

    def _browse(self):
        path, _ = QFileDialog.getOpenFileName(self, "Select spectrum file", self._win.last_dir(),
                                              "Spectra (*.csv *.txt *.dat *.tsv *.asc);;All files (*)")
        if path:
            self.set_path(path)
            self._win.set_last_dir(str(Path(path).parent))

    def _menu(self, pos):
        menu = QMenu(self)
        menu.addAction("Clear", lambda: self.set_path(""))
        menu.exec(self.mapToGlobal(pos))

    def dragEnterEvent(self, ev):
        if ev.mimeData().hasUrls():
            ev.acceptProposedAction()

    def dropEvent(self, ev):
        urls = [u for u in ev.mimeData().urls() if u.isLocalFile()]
        if urls:
            self.set_path(urls[0].toLocalFile())


class ColumnsBox(QGroupBox):
    """Which columns of the exported files hold the wavelength and the signal."""

    def __init__(self, with_absorption: bool = True):
        super().__init__("File columns (0 = first column)")
        grid = QGridLayout(self)
        self._spins: dict[str, tuple[QSpinBox, QSpinBox]] = {}
        kinds = [("fluorescence", "Fluorescence files", "Intensity")]
        if with_absorption:
            kinds.append(("absorption", "Absorption files", "Absorbance"))
        for row, (kind, label, what) in enumerate(kinds):
            wl, sig = QSpinBox(), QSpinBox()
            sig.setValue(1)
            for c, w in enumerate((QLabel(label), QLabel("Wavelength column"), wl, QLabel(f"{what} column"), sig)):
                grid.addWidget(w, row, c)
            self._spins[kind] = (wl, sig)
        grid.setColumnStretch(5, 1)

    def loader(self, kind: str = "fluorescence") -> dict:
        """Keyword arguments for :func:`read_spectrum`."""
        wl, sig = self._spins[kind]
        return dict(wavelength_column=wl.value(), intensity_column=sig.value())

    def set_loader(self, kind: str, loader: dict) -> None:
        wl, sig = self._spins[kind]
        wl.setValue(int(loader.get("wavelength_column", 0)))
        sig.setValue(int(loader.get("intensity_column", 1)))


def _show_error(parent, exc: Exception) -> None:
    """A problem with the user's input gets its message; anything else, a short traceback."""
    if isinstance(exc, (OSError, ValueError, KeyError)):
        QMessageBox.critical(parent, "Error", str(exc))
    else:
        QMessageBox.critical(parent, "Error", f"{exc}\n\n{traceback.format_exc(limit=3)}")


class Collapsible(QWidget):
    """A section with a clickable header that shows or hides its content (hidden by default)."""

    def __init__(self, title: str, content: QWidget):
        super().__init__()
        self.toggle = QToolButton(text=title, checkable=True)
        self.toggle.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.toggle.setArrowType(Qt.ArrowType.RightArrow)
        self.toggle.setStyleSheet("QToolButton { border: none; font-weight: bold; }")
        self.content = content
        content.setVisible(False)
        self.toggle.toggled.connect(self._toggled)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.toggle)
        lay.addWidget(content)

    def _toggled(self, on: bool):
        self.toggle.setArrowType(Qt.ArrowType.DownArrow if on else Qt.ArrowType.RightArrow)
        self.content.setVisible(on)


SAME_WAY_TEXT = (
    "Before continuing, make sure that every solvent blank was measured in exactly the same "
    "way as its solution:\n\n"
    "• fluorescence: same cuvette, excitation wavelength, slits, integration time, number of "
    "scans, detector settings, polarisers, scan range and step;\n"
    "• absorption: same cuvette and same spectrophotometer settings;\n"
    "• the fluorimeter's own emission correction was OFF for every spectrum (raw signal).\n\n"
    "fluorcal cannot check this from the files. Were they measured the same way?")

#: Recorded once the user has confirmed the above.
CONFIRMED_SETTINGS = {"instrument_emission_correction": "off"}


def confirm_measured_same_way(parent) -> bool:
    """Ask the user to confirm the blanks were recorded like their solutions.
    (A module-level function so tests can replace it.)"""
    answer = QMessageBox.question(parent, "Measured the same way?", SAME_WAY_TEXT,
                                  QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                                  QMessageBox.StandardButton.No)
    return answer == QMessageBox.StandardButton.Yes


def _number_field(text: str = "", placeholder: str = "") -> QLineEdit:
    """A line edit for an optional number (anything else cannot be typed)."""
    w = QLineEdit(text)
    w.setPlaceholderText(placeholder)
    w.setValidator(QDoubleValidator())
    return w


def _opt_float(edit: QLineEdit):
    t = edit.text().strip()
    if not t:
        return None
    return float(t)


class SettingsForm(QGroupBox):
    """The acquisition settings (all but the excitation wavelength), entered by the user
    because instrument files rarely record them. Everything except detector voltage and
    temperature is required.

    With ``per_standard=False`` the excitation bandpass, integration time and number of
    scans are left out: they may differ between standards (only between a sample and its
    blank must they agree), so the Build tab asks for them per standard."""

    def __init__(self, title: str, per_standard: bool = True):
        super().__init__(title)
        self.ex_slit = _dspin(2.0, 0.1, 30, " nm")
        self.em_slit = _dspin(2.0, 0.1, 30, " nm")
        self.int_time = _dspin(0.5, 0.001, 100, " s", 3)
        self.n_scans = QSpinBox()
        self.n_scans.setRange(1, 1000)
        self.units = QComboBox()
        self.units.addItems(["cps", "counts", "a.u."])
        self.signal_mode = QLineEdit("S1/R1")
        self.ex_pol, self.em_pol = QComboBox(), QComboBox()
        for c in (self.ex_pol, self.em_pol):
            c.addItems(["none", "0", "90", "54.7"])
            c.setEditable(True)
        self.voltage, self.temp = _number_field("", "optional"), _number_field("23", "optional")
        rows = [("Emission bandpass", self.em_slit)]
        if per_standard:
            rows += [("Excitation bandpass", self.ex_slit), ("Integration time", self.int_time),
                     ("Number of scans", self.n_scans)]
        rows += [("Signal channel", self.signal_mode), ("Intensity units", self.units),
                 ("Excitation polariser", self.ex_pol),
                 ("Emission polariser", self.em_pol), ("Detector voltage / V", self.voltage),
                 ("Temperature / °C", self.temp)]
        self.signal_mode.setToolTip("The raw, uncorrected signal channel (e.g. S1/R1, not S1c)")
        grid = QGridLayout(self)
        for i, (label, w) in enumerate(rows):
            grid.addWidget(QLabel(label), i // 2, 2 * (i % 2))
            grid.addWidget(w, i // 2, 2 * (i % 2) + 1)
        grid.setColumnStretch(1, 1)
        grid.setColumnStretch(3, 1)
        self._numbers = [("emission_slit_nm", self.em_slit)]
        if per_standard:
            self._numbers += [("excitation_slit_nm", self.ex_slit), ("integration_time_s", self.int_time)]
        self._per_standard = per_standard
        self._choices = (("intensity_units", self.units),
                         ("excitation_polariser", self.ex_pol), ("emission_polariser", self.em_pol))

    def values(self) -> dict:
        d = {k: w.value() for k, w in self._numbers}
        d.update({k: w.currentText().strip() for k, w in self._choices})
        if self._per_standard:
            d["n_scans"] = self.n_scans.value()
        d.update(signal_mode=self.signal_mode.text().strip(),
                 detector_voltage_V=_opt_float(self.voltage), temperature_C=_opt_float(self.temp))
        return {k: v for k, v in d.items() if v not in (None, "")}

    def set_values(self, cs: dict) -> None:
        for key, w in self._numbers:
            if key in cs:
                w.setValue(float(cs[key]))
        if self._per_standard and "n_scans" in cs:
            self.n_scans.setValue(int(float(cs["n_scans"])))
        for key, w in self._choices:
            if key in cs:
                v = cs[key]
                v = ("on" if v else "off") if isinstance(v, bool) else str(v)
                if w.findText(v) < 0:
                    w.addItem(v)
                w.setCurrentText(v)
        if "signal_mode" in cs:
            self.signal_mode.setText(str(cs["signal_mode"]))
        for key, w in (("detector_voltage_V", self.voltage), ("temperature_C", self.temp)):
            if key in cs:
                w.setText("" if cs[key] is None else str(cs[key]))


def _dspin(val, lo, hi, suffix="", dec=2) -> QDoubleSpinBox:
    w = QDoubleSpinBox()
    w.setRange(lo, hi)
    w.setDecimals(dec)
    w.setValue(val)
    w.setSuffix(suffix)
    return w


class BuildTab(QWidget):
    def __init__(self, win: "MainWindow"):
        super().__init__()
        self.win = win
        self.cf: CorrectionFunction | None = None

        controls = QWidget()
        cl = QVBoxLayout(controls)

        # --- run information (compact)
        g = QGroupBox("Run")
        rg = QGridLayout(g)
        self.instrument = QLineEdit()
        self.instrument.setPlaceholderText("Instrument, e.g. Horiba FluoroMax-4, R928P, serial …")
        self.operator, self.date, self.notes = QLineEdit(), QLineEdit(), QLineEdit()
        self.operator.setPlaceholderText("Operator")
        self.date.setPlaceholderText("Date")
        self.notes.setPlaceholderText("Notes (optional)")
        rg.addWidget(self.instrument, 0, 0, 1, 2)
        rg.addWidget(self.operator, 1, 0)
        rg.addWidget(self.date, 1, 1)
        rg.addWidget(self.notes, 2, 0, 1, 2)
        run_box = g

        # --- common acquisition settings
        self.settings = SettingsForm("Settings shared by every standard and blank "
                                     "(they define the instrument response)", per_standard=False)

        # --- file reading (advanced)
        self.columns = ColumnsBox()

        # --- standards
        g = QGroupBox("Standards: fluorescence and absorption of each solution and of its pure solvent")
        grid = QGridLayout(g)
        g.setToolTip("λex, excitation bandpass, integration time and number of scans may differ between "
                     "standards, but each blank must be recorded with its solution's values.")
        for c, t in enumerate(["Standard", "Solvent"] + [lab for _, lab in _PER_STANDARD]
                              + [lab for _, lab in _FILE_ROLES]):
            grid.addWidget(QLabel("<b>" + t.replace("\n", "<br>") + "</b>"), 0, c)
        self.rows: dict[str, dict] = {}
        for r, k in enumerate(STANDARD_ORDER, start=1):
            s = get_standard(k)
            lo, hi = s.useful_range_nm
            name = QLabel(get_standard(k).display_name)
            name.setToolTip(f"{s.full_name}\nScan at least {lo - 10:g}–{hi + 10:g} nm\nCAS {s.cas}")
            per = {"excitation_nm": _dspin(s.excitation_nm, 200, 900, "", 1),
                   "excitation_slit_nm": _dspin(2.0, 0.1, 30, ""),
                   "integration_time_s": _dspin(0.5, 0.001, 100, "", 3),
                   "n_scans": QSpinBox()}
            per["n_scans"].setRange(1, 1000)
            for w in per.values():
                w.setMaximumWidth(80)
            files = {role: FileField(win) for role, _ in _FILE_ROLES}
            grid.addWidget(name, r, 0)
            grid.addWidget(QLabel(s.solvent), r, 1)
            for c, (key, _) in enumerate(_PER_STANDARD, start=2):
                grid.addWidget(per[key], r, c)
            for c, (role, _) in enumerate(_FILE_ROLES, start=2 + len(_PER_STANDARD)):
                grid.addWidget(files[role], r, c)
                grid.setColumnStretch(c, 1)
            self.rows[k] = dict(per=per, **files)
        standards_box = g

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
        self.smooth = _dspin(0, 0, 100, " nm (0 = off)", 0)
        self.max_lin = _number_field("", "e.g. 2e6 (optional)")
        f.addRow("Noise model", self.noise)
        f.addRow("Normalise CF at", self.norm)
        f.addRow("Smooth final CF", self.smooth)
        f.addRow("Detector linear limit", self.max_lin)
        options_box = g

        # --- assemble: actions on top, then what you fill in, most important first
        h = QHBoxLayout()
        for item in (("Load manifest…", self.load_manifest), ("Save manifest…", self.save_manifest),
                     None, ("Check data", self.check), ("Build correction function", self.build),
                     ("Save results…", self.save_results)):
            if item is None:
                h.addStretch()
                continue
            text, slot = item
            b = QPushButton(text)
            b.clicked.connect(slot)
            h.addWidget(b)
            if text.startswith("Build"):
                b.setStyleSheet("font-weight: bold")
        cl.addLayout(h)
        cl.addWidget(standards_box)
        top = QHBoxLayout()
        top.addWidget(self.settings, 3)
        top.addWidget(run_box, 2)
        cl.addLayout(top)
        adv = QWidget()
        al = QVBoxLayout(adv)
        al.setContentsMargins(0, 0, 0, 0)
        al.addWidget(self.columns)
        al.addWidget(options_box)
        cl.addWidget(Collapsible("Advanced: file columns and build options", adv))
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
        split.setSizes([1000, 600])
        lay = QVBoxLayout(self)
        lay.addWidget(split)

    # ----------------------------------------------------------------------------------
    def common_settings(self) -> dict:
        return self.settings.values()

    def standard_settings(self, key: str) -> dict:
        """λex, excitation bandpass, integration time and scans of one standard (and its blank)."""
        return {k: w.value() for k, w in self.rows[key]["per"].items()}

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
            if not any(r[role].path() for role, _ in _FILE_ROLES):
                continue
            stds[k] = {"settings": self.standard_settings(k),   # apply to the sample AND its blank
                       "sample": r["sample"].path(), "blank": r["blank"].path(),
                       "absorption": {"sample": r["abs_sample"].path(), "blank": r["abs_blank"].path()}}
        return {"instrument": self.instrument.text(), "operator": self.operator.text(),
                "date": self.date.text(), "notes": self.notes.text(),
                "loader": self.columns.loader("fluorescence"),
                "absorption_loader": self.columns.loader("absorption"),
                "common_settings": self.common_settings(), "standards": stds, "options": self.options()}

    def collect(self) -> dict[str, Measurement] | None:
        """Read every file; returns None (after telling the user) if something is missing."""
        missing = []
        for k, r in self.rows.items():
            name = get_standard(k).display_name
            missing += [f"{name}: {label.replace(chr(10), ' ')}" for role, label in _FILE_ROLES if not r[role].path()]
        if missing:
            QMessageBox.warning(self, "Missing spectra",
                                "Every standard needs four spectra: fluorescence and absorption of the "
                                "solution, and of the pure solvent. Missing:\n\n• " + "\n• ".join(missing))
            return None
        common = self.common_settings()
        load, abs_load = self.columns.loader("fluorescence"), self.columns.loader("absorption")
        meas = {}
        for k, r in self.rows.items():
            absorption = Absorption(read_spectrum(r["abs_sample"].path(), **abs_load),
                                    read_spectrum(r["abs_blank"].path(), **abs_load))
            meas[k] = Measurement.recorded_identically(
                read_spectrum(r["sample"].path(), **load), read_spectrum(r["blank"].path(), **load),
                {**common, **self.standard_settings(k)}, absorption=absorption, name=k)
        return meas

    def _guard(self, fn):
        try:
            return fn()
        except CalibrationError as exc:
            self.report.setHtml("<h3>Correction function NOT built – fix the errors</h3>" + _report_html(exc.report))
            self.out_tabs.setCurrentWidget(self.report)
        except Exception as exc:  # show any reading error to the user rather than crash
            _show_error(self, exc)
        return None

    def check(self):
        def go():
            meas = self.collect()
            if meas is None:
                return
            rep = validate_standard_set(meas, max_linear_signal=self.options()["max_linear_signal"])
            self.report.setHtml("<h3>Data check</h3>" + _report_html(rep))
            plot_raw(meas, self.raw_plot.figure)
            self.raw_plot.redraw()
        self._guard(go)

    def build(self):
        def go():
            meas = self.collect()
            if meas is None or not confirm_measured_same_way(self):
                return
            for m in meas.values():
                m.sample_settings.values.update(CONFIRMED_SETTINGS)
                m.blank_settings.values.update(CONFIRMED_SETTINGS)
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
        doc = self.manifest_dict()
        doc["common_settings"].update(CONFIRMED_SETTINGS)  # confirmed before building
        save_manifest(out / "calibration.yaml", doc)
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
        self.settings.set_values(doc.get("common_settings") or {})
        self.columns.set_loader("fluorescence", doc.get("loader") or {})
        self.columns.set_loader("absorption", doc.get("absorption_loader") or {})
        notes = []
        for k, r in self.rows.items():
            m, paths = cal.measurements.get(k), cal.files.get(k, {})
            for role, _ in _FILE_ROLES:
                r[role].set_path(str(paths.get(role, "")))
            if m is None:
                continue
            for key, w in r["per"].items():
                v = m.sample_settings.get(key)
                if v not in (None, ""):
                    w.setValue(int(float(v)) if key == "n_scans" else float(v))
            diffs = m.settings_differences()
            if diffs:
                notes.append(f"{get_standard(k).display_name}: " + "; ".join(diffs))
        opts = cal.options
        if "noise_model" in opts:
            self.noise.setCurrentText(str(opts["noise_model"]))
        if opts.get("normalise") is not None:
            self.norm.setCurrentText(str(opts["normalise"]))
        self.smooth.setValue(float(opts.get("smooth_window_nm") or 0))
        self.max_lin.setText("" if opts.get("max_linear_signal") is None else str(opts["max_linear_signal"]))
        msg = f"<p>Loaded <code>{html.escape(str(path))}</code>.</p>"
        corrected = [get_standard(k).display_name for k, m in cal.measurements.items()
                     if str(m.sample_settings.get("instrument_emission_correction", "off")).lower()
                     in ("on", "true", "yes", "1")]
        if corrected:
            msg += ("<p style='color:#B00020'><b>This manifest records the instrument's own emission "
                    "correction as ON for: " + html.escape(", ".join(corrected)) + ". Those spectra "
                    "cannot be used: re-record them with the correction off.</b></p>")
        if notes:
            msg += ("<p style='color:#B00020'><b>This manifest records different settings for these "
                    "blanks and their samples, so the build will refuse them:</b><br>"
                    + "<br>".join(html.escape(n) for n in notes) + "</p>")
        self.report.setHtml(msg)


class ApplyTab(QWidget):
    def __init__(self, win: "MainWindow"):
        super().__init__()
        self.win = win
        self.cf: CorrectionFunction | None = None
        self.result = None

        controls = QWidget()
        cl = QVBoxLayout(controls)

        # actions on top
        hb = QHBoxLayout()
        b1, b2 = QPushButton("Correct spectrum"), QPushButton("Save corrected spectrum…")
        b1.setStyleSheet("font-weight: bold")
        b1.clicked.connect(self.correct)
        b2.clicked.connect(self.save)
        hb.addStretch()
        hb.addWidget(b1)
        hb.addWidget(b2)
        cl.addLayout(hb)

        # correction function: choosing the file loads it
        g = QGroupBox("Correction function")
        gl = QVBoxLayout(g)
        self.cf_file = FileField(win, "Choose correction_function.csv… (or build one in tab 1)")
        self.cf_file.changed.connect(lambda path: path and self.load_cf())
        self.cf_label = QLabel("No correction function loaded.")
        self.cf_label.setWordWrap(True)
        self.cf_label.setStyleSheet("color: #555")
        gl.addWidget(self.cf_file)
        gl.addWidget(self.cf_label)
        cl.addWidget(g)

        # the spectra
        g = QGroupBox("Spectra")
        fg = QGridLayout(g)
        self.sample, self.blank = FileField(win), FileField(win)
        self.abs_sample = FileField(win, "Optional")
        self.abs_blank = FileField(win, "Optional (needed with the solution's)")
        fg.addWidget(QLabel("<b>Solution</b>"), 0, 1)
        fg.addWidget(QLabel("<b>Pure solvent</b>"), 0, 2)
        fg.addWidget(QLabel("Fluorescence"), 1, 0)
        fg.addWidget(self.sample, 1, 1)
        fg.addWidget(self.blank, 1, 2)
        fg.addWidget(QLabel("Absorption"), 2, 0)
        fg.addWidget(self.abs_sample, 2, 1)
        fg.addWidget(self.abs_blank, 2, 2)
        fg.setColumnStretch(1, 1)
        fg.setColumnStretch(2, 1)
        self.ex = _dspin(400, 200, 1000, " nm", 1)
        fg.addWidget(QLabel("Excitation wavelength"), 3, 0)
        fg.addWidget(self.ex, 3, 1)
        cl.addWidget(g)

        self.settings = SettingsForm("How the sample AND its blank were recorded")
        cl.addWidget(self.settings)

        self.crop = QCheckBox("Drop points outside the correction function's range")
        self.wn = QCheckBox("Plot against wavenumber")
        self.wn.toggled.connect(self.replot)
        cl.addWidget(self.crop)
        cl.addWidget(self.wn)

        self.columns = ColumnsBox()
        cl.addWidget(Collapsible("Advanced: file columns", self.columns))

        self.report = QTextBrowser()
        cl.addWidget(self.report, 1)

        self.plot = PlotTab()
        split = QSplitter()
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(controls)
        split.addWidget(scroll)
        split.addWidget(self.plot)
        split.setSizes([650, 850])
        QVBoxLayout(self).addWidget(split)

    def set_cf(self, cf: CorrectionFunction, label: str):
        self.cf = cf
        lo, hi = cf.range
        st = ", ".join(f"{k}={v}" for k, v in cf.settings.items()) or "no settings recorded"
        self.cf_label.setText(f"Loaded {label}: {lo:g}–{hi:g} nm ({st})")
        # Start from the calibration's settings; the user must still check them against
        # how this sample was recorded (they are compared with the calibration's).
        self.settings.set_values(cf.settings)

    def load_cf(self):
        try:
            self.set_cf(CorrectionFunction.load(self.cf_file.path()), Path(self.cf_file.path()).name)
        except Exception as exc:
            _show_error(self, exc)

    def correct(self):
        if self.cf is None:
            QMessageBox.information(self, "No correction function", "Load or build a correction function first.")
            return
        if not (self.sample.path() and self.blank.path()):
            QMessageBox.warning(self, "Blank required", "Select both the sample spectrum and its solvent blank.")
            return
        if bool(self.abs_sample.path()) != bool(self.abs_blank.path()):
            QMessageBox.warning(self, "Absorption blank required",
                                "Absorption spectra are optional here, but if you give the solution's you "
                                "must also give the pure solvent's (same cuvette, same settings).")
            return
        if not confirm_measured_same_way(self):
            return
        try:
            load, abs_load = self.columns.loader("fluorescence"), self.columns.loader("absorption")
            s = {**self.settings.values(), **CONFIRMED_SETTINGS, "excitation_nm": self.ex.value()}
            absorption = None
            if self.abs_sample.path():
                absorption = Absorption(read_spectrum(self.abs_sample.path(), **abs_load),
                                        read_spectrum(self.abs_blank.path(), **abs_load))
            m = Measurement.recorded_identically(read_spectrum(self.sample.path(), **load),
                                                 read_spectrum(self.blank.path(), **load), s,
                                                 absorption=absorption, name=Path(self.sample.path()).stem)
            self.result = apply_correction(m, self.cf, crop=self.crop.isChecked())
            self.report.setHtml(_report_html(self.result.report))
            self.replot()
        except CalibrationError as exc:
            self.result = None
            self.report.setHtml("<h3>Not corrected</h3>" + _report_html(exc.report))
        except Exception as exc:
            _show_error(self, exc)

    def replot(self):
        if self.result is not None:
            plot_corrected(self.result, self.plot.figure, wavenumber=self.wn.isChecked())
            self.plot.redraw()

    def save(self):
        if self.result is None:
            return
        default = str(Path(self.sample.path()).with_name(Path(self.sample.path()).stem + "_corrected.csv"))
        path, _ = QFileDialog.getSaveFileName(self, "Save corrected spectrum", default, "CSV (*.csv)")
        if path:
            self.result.save(path)
            self.plot.figure.savefig(Path(path).with_suffix(".png"), dpi=150)


class HelpTab(QTextBrowser):
    def __init__(self):
        super().__init__()
        self.setOpenExternalLinks(True)
        self.setSearchPaths([str(_DOCS)])   # so relative image paths (figures/...) resolve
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
