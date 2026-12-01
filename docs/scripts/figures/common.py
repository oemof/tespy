"""Helpers of the figure jobs."""
import json
import runpy
import sys
from pathlib import Path

from matplotlib import pyplot as plt
from matplotlib.offsetbox import AnchoredOffsetbox

ROOT = Path(__file__).resolve().parents[3]
TUTORIALS = ROOT / "tutorial"
DOCS = ROOT / "docs"

#: Size of the thumbnails on the overview pages in inches.
THUMBNAIL_SIZE = (4, 3)


def run_tutorial(script):
    """Run a tutorial script in the current directory and return its names.

    The folder of the script is importable during the run, e.g. for the
    model module of the heat pump exergy tutorial.
    """
    path = TUTORIALS / script
    sys.path.insert(0, str(path.parent))
    try:
        return runpy.run_path(str(path), run_name="__main__")
    finally:
        sys.path.remove(str(path.parent))


def run_notebook(notebook):
    """Run the code cells of a docs notebook and return its names.

    IPython magics are skipped, the figures stay open for the caller.
    """
    with open(DOCS / notebook, encoding="utf-8") as f:
        cells = json.load(f)["cells"]
    namespace = {"__name__": "__main__"}
    for cell in cells:
        if cell["cell_type"] != "code":
            continue
        source = "".join(
            line for line in cell["source"] if not line.lstrip().startswith("%")
        )
        exec(compile(source, str(notebook), "exec"), namespace)
    return namespace


def thumbnail(figure, axis_lines=True):
    """Turn a figure into a thumbnail: the data with the x and y axis lines,
    without ticks, text, logo, color bar and background, in the size of the
    thumbnails."""
    for ax in list(figure.axes):
        if ax.get_label() == "<colorbar>":
            figure.delaxes(ax)
            continue
        ax.grid(False)
        ax.set_title("")
        ax.set_title("", loc="left")
        ax.set_xlabel("")
        ax.set_ylabel("")
        ax.tick_params(
            which="both", length=0, labelbottom=False, labelleft=False,
            labeltop=False, labelright=False
        )
        if ax.get_legend() is not None:
            ax.get_legend().remove()
        for artist in list(ax.texts) + ax.findobj(AnchoredOffsetbox):
            artist.remove()
        ax.set_facecolor("none")
        for side, spine in ax.spines.items():
            spine.set_visible(axis_lines and side in ("left", "bottom"))
    figure.suptitle("")
    for legend in list(figure.legends):
        legend.remove()
    figure.set_facecolor("none")
    figure.set_size_inches(*THUMBNAIL_SIZE)
    return figure


def new_figure(size=(9, 4.5), **kwargs):
    """Figure with constrained layout in the active style."""
    return plt.subplots(figsize=size, layout="constrained", **kwargs)
