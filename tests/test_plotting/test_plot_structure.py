import pytest
from conftest import build_heat_pump
from matplotlib.colors import to_hex
from matplotlib.patches import FancyBboxPatch

from tespy.plotting import incidence_matrix_data
from tespy.plotting import plot_incidence_matrix
from tespy.plotting import plot_incidence_matrix_plotly
from tespy.plotting.render import _cell_colors
from tespy.plotting.structure import COUPLED_BLOCK
from tespy.plotting.structure import EARLIER_BLOCK
from tespy.plotting.structure import EMPTY
from tespy.plotting.structure import ENTRY
from tespy.plotting.style import get_style


@pytest.fixture(scope="module")
def coupled():
    """Heat pump with a pinch specification, which couples three equations."""
    nw = build_heat_pump()
    nw.get_conn("3").set_attr(T_bubble=None)
    nw.get_comp("condenser").set_attr(td_pinch=5)
    nw.solve("design")
    assert nw.status == 0
    return nw


def _entries(description):
    """Cells with a dependency and their kind."""
    z = description.series[0].z
    return {
        (i, j): z[i][j] for i in range(len(z)) for j in range(len(z[i]))
        if z[i][j] != EMPTY
    }


def test_incidence_matrix_has_one_entry_per_dependency(coupled):
    incidence = coupled.problem.get_incidence()
    description = incidence_matrix_data(coupled)
    assert description.kind == "incidence_matrix"
    z = description.series[0].z
    assert len(z) == len(incidence)
    assert len(z[0]) == len({v for deps in incidence.values() for v in deps})
    entries = _entries(description)
    assert len(entries) == sum(len(deps) for deps in incidence.values())
    assert set(entries.values()) == {ENTRY}


def test_rows_and_columns_are_labeled(coupled):
    description = incidence_matrix_data(coupled)
    equations, variables = description.y_axis.tick_labels, description.x_axis.tick_labels
    assert len(equations) == len(description.series[0].z)
    assert len(set(equations)) == len(equations)
    assert len(set(variables)) == len(variables)
    assert any(label.startswith("condenser.") for label in equations)
    # the first equation is at the top
    assert description.y_axis.range[0] > description.y_axis.range[1]


def test_block_order_is_lower_triangular(coupled):
    description = incidence_matrix_data(coupled, block_order=True)
    blocks = description.extra["blocks"]
    assert [b["size"] for b in blocks] == [3, 1, 1]
    block_of_row = {
        row: b for b in blocks
        for row in range(b["start"], b["start"] + b["size"])
    }
    entries = _entries(description)
    for (row, column), kind in entries.items():
        block = block_of_row[row]
        assert column < block["start"] + block["size"]
        if column < block["start"]:
            assert kind == EARLIER_BLOCK
        elif block["size"] > 1:
            assert kind == COUPLED_BLOCK
        else:
            assert kind == ENTRY
    assert {EARLIER_BLOCK, COUPLED_BLOCK, ENTRY} == set(entries.values())


def test_matplotlib_plot(coupled):
    style = get_style("tespy")
    description = incidence_matrix_data(coupled, block_order=True)
    ax = plot_incidence_matrix(coupled, block_order=True)
    cells = [p for p in ax.patches if isinstance(p, FancyBboxPatch) and p.get_fill()]
    z = description.series[0].z
    assert len(cells) == len(z) * len(z[0])
    colors = {to_hex(p.get_facecolor()) for p in cells}
    assert colors == set(_cell_colors(style))
    # the colors mark kinds of entries: no color bar, no frame
    assert len(ax.figure.axes) == 1
    assert not any(spine.get_visible() for spine in ax.spines.values())
    assert ax.yaxis_inverted()
    labels = [t.get_text() for t in ax.get_yticklabels()]
    assert labels == description.y_axis.tick_labels


def test_plotly_plot(coupled):
    """Rounded cells in the style colors, square and with the first
    equation at the top."""
    style = get_style("tespy")
    description = incidence_matrix_data(coupled, block_order=True)
    figure = plot_incidence_matrix_plotly(coupled, block_order=True)
    shapes = [
        shape for shape in figure.layout.shapes
        if shape.type == "path" and shape.line.dash != "dash"
    ]
    assert {shape.fillcolor for shape in shapes} == set(_cell_colors(style))
    z = description.series[0].z
    assert sum(shape.path.count("M") for shape in shapes) == len(z) * len(z[0])
    layout = figure.layout
    assert layout.yaxis.autorange == "reversed"
    assert layout.yaxis.scaleanchor == "x"
    assert list(layout.yaxis.ticktext) == description.y_axis.tick_labels
    assert len(layout.images) == 1


def test_plotly_hover_names_equation_and_variable(coupled):
    description = incidence_matrix_data(coupled, block_order=True)
    trace = plot_incidence_matrix_plotly(coupled, block_order=True).data[0]
    assert "%{text}" in trace.hovertemplate
    assert description.y_axis.tick_labels[0] in trace.text[0][0]
    assert description.x_axis.tick_labels[1] in trace.text[0][1]


def test_coupled_blocks_have_a_boundary(coupled):
    description = incidence_matrix_data(coupled, block_order=True)
    boxes = [a for a in description.annotations if a.kind == "box"]
    assert len(boxes) == 1
    assert boxes[0].x == [-0.5, 2.5] and boxes[0].y == [-0.5, 2.5]
    assert not incidence_matrix_data(coupled).annotations


def test_block_boundary_is_drawn_dashed(coupled):
    ax = plot_incidence_matrix(coupled, block_order=True)
    outlines = [
        p for p in ax.patches
        if isinstance(p, FancyBboxPatch) and not p.get_fill()
    ]
    assert len(outlines) == 1
    assert outlines[0].get_linestyle() == "--"
    figure = plot_incidence_matrix_plotly(coupled, block_order=True)
    assert len([s for s in figure.layout.shapes if s.line.dash == "dash"]) == 1


def _block_extent(ax):
    from matplotlib.offsetbox import AnchoredOffsetbox

    ax.figure.canvas.draw()
    block = ax.findobj(AnchoredOffsetbox)[0]
    return block.get_window_extent().transformed(ax.transAxes.inverted())


def test_matplotlib_logo_is_next_to_the_matrix(coupled):
    ax = plot_incidence_matrix(coupled, block_order=True)
    box = _block_extent(ax)
    assert box.x0 > 1 and box.y1 == pytest.approx(1, abs=0.05)


def test_matplotlib_logo_at_a_given_corner_of_the_matrix(coupled):
    box = _block_extent(plot_incidence_matrix(coupled, logo_location="lower left"))
    assert box.x1 < 0.5 and box.y0 < 0.5


def test_recessive_cells_are_the_entry_color_faded_into_the_surface():
    from matplotlib.colors import to_rgb

    for name in ("tespy", "tespy-dark"):
        style = get_style(name)
        empty, recessive, entry, _ = _cell_colors(style)
        for r, e, s in zip(to_rgb(recessive), to_rgb(entry), to_rgb(style.surface)):
            assert min(e, s) - 1e-2 <= r <= max(e, s) + 1e-2
