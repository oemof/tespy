import os
import runpy
import sys

import matplotlib
import pytest

path = os.path.join(
    os.path.dirname(__file__), "..", "tutorial", "heat_pump_exergy"
)
scripts = (
    os.path.join(path, f)
    for f in os.listdir(path)
    if f.endswith(".py") and f != "plots.py"
)


class add_path():
    def __init__(self, path):
        self.path = path

    def __enter__(self):
        sys.path.insert(0, self.path)

    def __exit__(self, exc_type, exc_value, traceback):
        try:
            sys.path.remove(self.path)
        except ValueError:
            pass


@pytest.mark.parametrize('script', scripts)
def test_tutorial_execution(script, tmp_path, monkeypatch):
    # the outputs of the tutorial go to a temporary folder, its plot style
    # does not leak into other tests
    monkeypatch.chdir(tmp_path)
    try:
        with add_path(path), matplotlib.rc_context():
            runpy.run_path(script)
    except ModuleNotFoundError:
        pytest.skip("Test skipped due to missing dependency.")
