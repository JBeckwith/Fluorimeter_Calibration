"""Entry point for the fluorcal desktop GUI."""

from __future__ import annotations

import sys


def run() -> int:
    import matplotlib

    matplotlib.use("QtAgg")
    from PyQt6.QtWidgets import QApplication

    from .main_window import MainWindow

    app = QApplication.instance() or QApplication(sys.argv)
    app.setApplicationName("fluorcal")
    win = MainWindow()
    win.show()
    return app.exec()


if __name__ == "__main__":
    sys.exit(run())
