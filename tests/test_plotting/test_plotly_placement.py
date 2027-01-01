"""Plotly figures have a fixed design size and place legend, logo and
information where matplotlib places them."""
import sys

import matplotlib
import pytest

matplotlib.use("Agg")

from matplotlib import pyplot as plt  # noqa: E402
from matplotlib.offsetbox import AnchoredOffsetbox  # noqa: E402

from tespy.plotting import get_style  # noqa: E402
from tespy.plotting import plot_property_diagram  # noqa: E402
from tespy.plotting import plot_property_diagram_plotly  # noqa: E402
from tespy.plotting import settings  # noqa: E402
from tespy.plotting.description import Annotation  # noqa: E402
from tespy.plotting.description import Axis  # noqa: E402
from tespy.plotting.description import PlotDescription  # noqa: E402
from tespy.plotting.description import Series  # noqa: E402
from tespy.plotting.render import _draw_plotly_grid  # noqa: E402
from tespy.plotting.render import draw_matplotlib  # noqa: E402
from tespy.plotting.render import draw_plotly  # noqa: E402

#: Corner codes of matplotlib's AnchoredOffsetbox.
LOC_NAMES = {1: "upper right", 2: "upper left", 3: "lower left", 4: "lower right"}


@pytest.fixture(autouse=True)
def _clean():
    settings.reset_defaults()
    yield
    settings.reset_defaults()
    plt.close("all")


def _sweep(corner=None, annotations=()):
    """Two series, their points in one corner of the plot if given."""
    if corner is None:
        x, y = [0.4, 0.5, 0.6], [0.4, 0.5, 0.6]
    else:
        x0, y0 = (0.9 if "right" in corner else 0.0), (0.9 if "upper" in corner else 0.0)
        x, y = [x0 + 0.01 * i for i in range(10)], [y0 + 0.01 * i for i in range(10)]
    return PlotDescription(
        kind="sweep", x_axis=Axis("x", range=[0, 1]), y_axis=Axis("y", range=[0, 1]),
        series=[
            Series("first series", x=x, y=y, kind="markers", slot=0),
            Series("second series", x=x, y=y, kind="markers", slot=1),
        ],
        annotations=list(annotations), info=["sweep"],
    )


def _matplotlib_corner(ax):
    boxes = [a for a in ax.findobj(AnchoredOffsetbox) if a.loc in LOC_NAMES]
    return LOC_NAMES[boxes[-1].loc]


def _plotly_corner(figure):
    image = figure.layout.images[-1]
    y = image.y - image.sizey / 2 if image.yanchor == "top" else image.y + image.sizey / 2
    return f"{'upper' if y > 0.5 else 'lower'} {'right' if image.x > 0.5 else 'left'}"


def test_plotly_figures_are_drawn_for_the_docs_column():
    figure = draw_plotly(_sweep())
    assert (figure.layout.width, figure.layout.height) == (640, 440)
    grid = _draw_plotly_grid([_sweep(), _sweep()])
    assert grid.layout.width == 960


@pytest.mark.parametrize("corner", ["lower right", "upper left", "upper right", "lower left"])
def test_plotly_takes_the_corner_of_matplotlib(corner):
    description = _sweep(corner)
    expected = _matplotlib_corner(draw_matplotlib(description))
    assert expected != corner
    assert _plotly_corner(draw_plotly(description)) == expected


@pytest.mark.parametrize("corner", ["upper right", "lower right", "upper left"])
def test_legend_logo_and_lines_share_one_left_edge(corner):
    figure = draw_plotly(_sweep(), logo_location=corner)
    plot_width = 640 - figure.layout.margin.l - figure.layout.margin.r
    image, lines = figure.layout.images[0], figure.layout.annotations[-1]
    legend = figure.layout.legend
    assert image.xanchor == lines.xanchor == legend.xanchor == "left"
    assert image.x == pytest.approx(lines.x)
    # the legend draws its entries with an inner padding of about 5 px
    assert legend.x == pytest.approx(image.x - 5 / plot_width)
    assert image.sizex * plot_width == pytest.approx(80)
    if "right" in corner:
        assert 0.6 < image.x < 0.99


@pytest.mark.parametrize("corner", ["upper left", "lower left"])
def test_legend_above_logo_above_lines(corner):
    figure = draw_plotly(_sweep(), logo_location=corner)
    image, lines = figure.layout.images[0], figure.layout.annotations[-1]
    legend = figure.layout.legend
    logo_top = image.y if image.yanchor == "top" else image.y + image.sizey
    logo_bottom = logo_top - image.sizey
    lines_top = lines.y if lines.yanchor == "top" else None
    assert legend.y >= logo_top
    if lines_top is not None:
        assert lines_top <= logo_bottom
    else:
        assert lines.y < logo_bottom


def test_legend_without_logo_is_in_the_corner_as_well():
    figure = draw_plotly(_sweep("upper left"), logo=False)
    assert len(figure.layout.images) == 0
    assert figure.layout.legend.x < 1 and figure.layout.legend.y < 0.5


def test_labels_of_annotations_count_as_data():
    label = Annotation("text", x=[0.9], y=[0.1], text="design point")
    description = _sweep(annotations=[label])
    assert _matplotlib_corner(draw_matplotlib(description)) != "lower right"
    assert _plotly_corner(draw_plotly(description)) != "lower right"


def test_label_of_a_vertical_line_sits_at_the_top():
    lower = [0.0, 0.05, 0.1, 0.9, 0.95, 1.0]
    description = PlotDescription(
        kind="sweep", x_axis=Axis("x", range=[0, 1]), y_axis=Axis("y", range=[0, 1]),
        series=[Series("data", x=lower, y=[0.0] * 6, kind="markers")],
    )
    # the upper corners are free, the first of them is the upper right one
    assert _matplotlib_corner(draw_matplotlib(description)) == "upper right"
    description.annotations = [Annotation("vline", x=[0.9], y=[None], text="limit")]
    assert _matplotlib_corner(draw_matplotlib(description)) == "upper left"
    assert _plotly_corner(draw_plotly(description)) == "upper left"


def test_property_diagram_takes_the_corner_of_matplotlib(heat_pump):
    for diagram in ("ph", "Ts", "pT"):
        ax = plot_property_diagram(heat_pump, "1", diagram)
        expected = _matplotlib_corner(ax)
        figure = plot_property_diagram_plotly(heat_pump, "1", diagram)
        box = figure.layout.shapes[0]
        x, y = (box.x0 + box.x1) / 2, (box.y0 + box.y1) / 2
        assert f"{'upper' if y > 0.5 else 'lower'} {'right' if x > 0.5 else 'left'}" == expected
        assert (figure.layout.width, figure.layout.height) == (640, 480)


def test_block_on_filled_areas_is_one_box_with_the_logo():
    description = PlotDescription(
        kind="operating_map", x_axis=Axis("x"), y_axis=Axis("y"), z_axis=Axis("z"),
        series=[Series("z", x=[0, 1, 2], y=[0, 1], z=[[1, 2, 3], [2, 3, 4]], kind="heatmap")],
    )
    figure = draw_plotly(description)
    box, lines = figure.layout.images[0], figure.layout.annotations[-1]
    assert box.source.startswith("data:image/svg+xml") and box.sizing == "stretch"
    assert lines.bgcolor in (None, "rgba(0,0,0,0)")
    assert box.x < lines.x < box.x + box.sizex
    top = box.y if box.yanchor == "top" else box.y + box.sizey
    assert top - box.sizey < lines.y < top


def test_matrix_starts_below_the_title():
    """Plotly widens the left margin for long tick labels only when it
    draws: the margin is estimated, so that the square cells fill the plot
    area, the rest goes below the matrix."""
    labels = [f"component {i}.energy_balance_constraints" for i in range(4)]
    description = PlotDescription(
        kind="incidence_matrix", title="matrix",
        x_axis=Axis("variable", tick_labels=["m0", "m1", "h0", "h1"]),
        y_axis=Axis("equation", tick_labels=labels),
        series=[Series("entries", x=[0, 1, 2, 3], y=[0, 1, 2, 3], z=[[1] * 4] * 4, kind="cells")],
    )
    figure = draw_plotly(description)
    margin = figure.layout.margin
    assert margin.l > max(len(label) for label in labels) * 9 * 0.6
    assert figure.layout.yaxis.constraintoward == "top"
    plot_width = figure.layout.width - margin.l - margin.r
    plot_height = figure.layout.height - margin.t - margin.b
    assert plot_height == pytest.approx(plot_width)


def test_plotly_diagram_with_svg_logo_needs_no_rasterizer(heat_pump, tmp_path, monkeypatch):
    monkeypatch.setitem(sys.modules, "cairosvg", None)
    path = tmp_path / "company.svg"
    path.write_text(
        "<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 300 100'>"
        "<rect width='300' height='100'/></svg>"
    )
    style = get_style("tespy").derive("company", logo=path)
    figure = plot_property_diagram_plotly(heat_pump, "1", style=style)
    assert len(figure.layout.images) == 2


def test_label_on_a_heat_map_counts_in_its_corner():
    description = PlotDescription(
        kind="operating_map", x_axis=Axis("x"), y_axis=Axis("y"), z_axis=Axis("z"),
        series=[Series("z", x=[0, 1, 2], y=[0, 1], z=[[1, 2, 3], [2, 3, 4]], kind="heatmap")],
        annotations=[Annotation("text", x=[1.9], y=[0.05], text="design point")],
    )
    assert _matplotlib_corner(draw_matplotlib(description)) != "lower right"
    assert _plotly_corner(draw_plotly(description)) != "lower right"


def test_panels_keep_a_width_in_narrow_grids():
    figure = _draw_plotly_grid([_sweep()] * 3, columns=3, width=350)
    domains = [figure.layout[f"xaxis{n or ''}"].domain for n in ("", 2, 3)]
    assert all(high - low > 0.1 for low, high in domains)
    assert all(a[1] < b[0] for a, b in zip(domains, domains[1:]))
