"""Regenerate the figures of the documentation in the TESPy styles.

Every figure is written twice to :code:`docs/_static/images`, or to the path
inside :code:`docs` a job gives: with the light style as :code:`<name>.svg`
and with the dark style as :code:`<name>_darkmode.svg`. Run it from the repository root with the sources
of the checkout:

.. code-block:: bash

    PYTHONPATH=src python docs/scripts/update_figures.py            # all figures
    PYTHONPATH=src python docs/scripts/update_figures.py rankine    # some jobs
    PYTHONPATH=src python docs/scripts/update_figures.py --list     # job names

The jobs are defined in :code:`docs/scripts/figures/`.
"""
import argparse
import contextlib
import io
import os
import re
import shutil
import sys
import tempfile
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

from matplotlib import pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))

from figures import JOBS  # noqa: E402
from figures import standalone  # noqa: E402, F401
from figures import tutorials  # noqa: E402, F401
from figures.common import DOCS  # noqa: E402

from tespy.plotting import get_style  # noqa: E402
from tespy.plotting import reset_defaults  # noqa: E402
from tespy.plotting import set_defaults  # noqa: E402

IMAGES = DOCS / "_static" / "images"
#: Style and file name suffix of the two variants of every figure.
VARIANTS = {"tespy": "", "tespy-dark": "_darkmode"}


def _stable_ids(path):
    """Number the clip path ids in the order they appear: matplotlib derives
    some of them from object ids, which change with every run."""
    text = path.read_text(encoding="utf-8")
    ids = dict.fromkeys(re.findall(r'id="(p[0-9a-f]{10})"', text))
    for number, old in enumerate(ids):
        text = text.replace(old, f"clip{number}")
    path.write_text(text, encoding="utf-8")


@contextlib.contextmanager
def _working_directory(path):
    previous = os.getcwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(previous)


def _quiet(verbose):
    output = contextlib.ExitStack()
    if not verbose:
        output.enter_context(contextlib.redirect_stdout(io.StringIO()))
        output.enter_context(contextlib.redirect_stderr(io.StringIO()))
    return output


def render(name, verbose=False):
    """Run a figure job with both styles and write its figures."""
    func, prepare = JOBS[name]
    if prepare is not None:
        with (
            tempfile.TemporaryDirectory() as folder, _working_directory(folder),
            matplotlib.rc_context(), _quiet(verbose)
        ):
            data = prepare()
            plt.close("all")
    written = []
    for style_name, suffix in VARIANTS.items():
        set_defaults(style=style_name)
        style = get_style(style_name)
        with (
            tempfile.TemporaryDirectory() as folder, _working_directory(folder),
            matplotlib.rc_context(style.rc_params()), _quiet(verbose)
        ):
            figures = func(style) if prepare is None else func(data, style)
            for target, figure in figures.items():
                # a job gives a name in the image folder or a path in docs
                folder = DOCS if isinstance(target, Path) else IMAGES
                path = folder / f"{target}{suffix}.svg"
                path.parent.mkdir(parents=True, exist_ok=True)
                if isinstance(figure, (str, Path)):
                    shutil.copyfile(figure, path)
                else:
                    # the figure decides its background, e.g. none for thumbnails
                    figure.savefig(path, facecolor=figure.get_facecolor())
                _stable_ids(path)
                written.append(path)
            plt.close("all")
        reset_defaults()
    return written


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("jobs", nargs="*", help="jobs to run, all if none is given")
    parser.add_argument("--list", action="store_true", help="list the jobs and exit")
    parser.add_argument("--verbose", action="store_true", help="show the output of the jobs")
    args = parser.parse_args(argv)

    if args.list:
        print("\n".join(sorted(JOBS)))
        return
    unknown = set(args.jobs) - set(JOBS)
    if unknown:
        parser.error(f"unknown jobs {', '.join(sorted(unknown))}, see --list")

    # reproducible SVG files: no creation date, stable element ids
    os.environ.setdefault("SOURCE_DATE_EPOCH", "0")
    matplotlib.rcParams["svg.hashsalt"] = "tespy-docs"
    for name in args.jobs or sorted(JOBS):
        start = time.perf_counter()
        written = render(name, args.verbose)
        files = ", ".join(str(path.relative_to(DOCS)) for path in written)
        print(f"{name} ({time.perf_counter() - start:.0f} s): {files}")


if __name__ == "__main__":
    main()
