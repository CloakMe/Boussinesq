"""GUI launcher for the 2D Python starters (python/run_be2d.py, python/test_schemes_2d.py).

    py -3.14 gui_launcher.py

The same window as ../1D/gui_launcher.py, whose code it uses: the form is built from the script's own
argparse definition, the script runs as a separate process in its folder, its output streams into the
window and its plot windows open as usual. So are the sequences of runs: several values in --h, --beta1,
--c run the script once for every combination, with tau halved from one h to the next, after every
run has passed the stability check of the schemes (run_be2d.py --check-stability); three lists or
more than 12 runs are confirmed first. See the docstring there.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "1D"))

import gui_launcher as launcher  # noqa: E402  (the 1D one: this file is not on sys.path as a module)

launcher.HERE = HERE
launcher.FOLDERS = ("python",)
launcher.TITLE = "Boussinesq 2D starters"

if __name__ == "__main__":
    launcher.main_gui()
