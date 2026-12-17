#!/usr/bin/env python3
"""Start the fluorcal GUI without installing the package (``python run_gui.py``)."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))

from fluorcal.gui.app import run  # noqa: E402

if __name__ == "__main__":
    sys.exit(run())
