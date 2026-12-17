"""Smoke test of the GUI (offscreen). Skipped if PyQt6 cannot start."""
import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
QtWidgets = pytest.importorskip("PyQt6.QtWidgets")


def test_gui_build_and_apply(tmp_path):
    import matplotlib
    matplotlib.use("QtAgg")
    from fluorcal.gui.main_window import MainWindow
    from fluorcal.synthetic import make_synthetic_dataset

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    manifest = make_synthetic_dataset(tmp_path)
    win = MainWindow()
    win.build_tab.populate_from_manifest(str(manifest))
    assert all(r["same"].isChecked() for r in win.build_tab.rows.values())
    win.build_tab.build()
    assert win.build_tab.cf is not None and win.build_tab.cf.range == (310, 844)
    doc = win.build_tab.manifest_dict()
    assert len(doc["standards"]) == 6
    at = win.apply_tab
    at.sample.setText(str(tmp_path / "data/unknown_sample.csv"))
    at.blank.setText(str(tmp_path / "data/unknown_blank_methanol.csv"))
    at.same.setChecked(True)
    at.crop.setChecked(True)
    at.correct()
    assert at.result is not None
    win.close()
    app.processEvents()
