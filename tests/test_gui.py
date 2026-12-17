"""Smoke test of the GUI (offscreen). Skipped if PyQt6 cannot start."""
import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
QtWidgets = pytest.importorskip("PyQt6.QtWidgets")


def test_gui_build_and_apply(tmp_path, monkeypatch):
    import matplotlib
    matplotlib.use("QtAgg")
    from fluorcal.gui import main_window
    from fluorcal.gui.main_window import MainWindow
    from fluorcal.synthetic import make_synthetic_dataset

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    manifest = make_synthetic_dataset(tmp_path)
    asked = []
    monkeypatch.setattr(main_window, "confirm_measured_same_way", lambda parent: asked.append(1) or True)
    win = MainWindow()
    win.build_tab.populate_from_manifest(str(manifest))
    win.build_tab.build()
    assert win.build_tab.cf is not None and win.build_tab.cf.range == (310, 844)
    # not a GUI field: confirmed in the popup, then recorded
    assert win.build_tab.cf.settings["instrument_emission_correction"] == "off"
    doc = win.build_tab.manifest_dict()
    assert len(doc["standards"]) == 6
    # what the GUI saves, it can load again, with the same files and settings
    from fluorcal import load_manifest, save_manifest
    save_manifest(tmp_path / "saved.yaml", doc)
    again = load_manifest(tmp_path / "saved.yaml")
    assert again.files == load_manifest(manifest).files
    assert again.measurements["DCM"].sample_settings.excitation_nm == 460
    win.build_tab.populate_from_manifest(str(tmp_path / "saved.yaml"))
    assert win.build_tab.rows["TPB"]["abs_blank"].path().endswith("TPB_absorption_blank_cyclohexane.csv")
    at = win.apply_tab
    at.sample.set_path(str(tmp_path / "data/unknown_sample.csv"))
    at.blank.set_path(str(tmp_path / "data/unknown_blank_methanol.csv"))
    at.crop.setChecked(True)
    at.correct()
    assert at.result is not None
    assert len(asked) == 2  # once before building, once before correcting
    win.close()
    app.processEvents()
