import os
import runpy

import matplotlib
import pytest

path = os.path.join(os.path.dirname(__file__), "..", "tutorial", "advanced")
scripts = (os.path.join(path, f) for f in os.listdir(path) if f.endswith(".py"))


@pytest.mark.parametrize('script', scripts)
def test_tutorial_execution(script, tmp_path, monkeypatch):
    # the outputs of the tutorial go to a temporary folder, its plot style
    # does not leak into other tests
    monkeypatch.chdir(tmp_path)
    try:
        if "compressor_with_cooling.py" in script:
            pytest.skip("Tutorial script execution testing skipped")
        else:
            with matplotlib.rc_context():
                runpy.run_path(script)
    except ModuleNotFoundError:
        pytest.skip("Test skipped due to missing dependency")
