import matplotlib
import pytest

matplotlib.use("Agg")

from matplotlib import pyplot as plt  # noqa: E402
from matplotlib.colors import to_hex  # noqa: E402
from matplotlib.offsetbox import AnchoredOffsetbox  # noqa: E402
from matplotlib.offsetbox import OffsetImage  # noqa: E402

from tespy.plotting import settings  # noqa: E402
from tespy.plotting.description import Annotation  # noqa: E402
from tespy.plotting.description import Axis  # noqa: E402
from tespy.plotting.description import PlotDescription  # noqa: E402
from tespy.plotting.description import Series  # noqa: E402
from tespy.plotting.render import draw_matplotlib  # noqa: E402
from tespy.plotting.render import draw_plotly  # noqa: E402
from tespy.plotting.style import get_style  # noqa: E402

STYLES = ["tespy", "tespy-dark", "tespy-paper"]


@pytest.fixture(autouse=True)
def _clean():
    settings.reset_defaults()
    yield
    settings.reset_defaults()
    plt.close("all")


def _lines():
    return PlotDescription(
        kind="qt_diagram",
        title="condenser",
        x_axis=Axis("heat transferred", "kW"),
        y_axis=Axis("temperature", "°C"),
        series=[
            Series(
                "hot side", x=[0.0, 10.0], y=[60.0, 80.0], role="hot",
                kind="line+markers", fields={"T": [60.0, 80.0]},
                units={"T": "°C"}, references=[{"connection": "a"}, {"connection": "b"}]
            ),
            Series("cold side", x=[0.0, 10.0], y=[50.0, 55.0], role="cold"),
        ],
        annotations=[
            Annotation("segment", x=[0, 0], y=[50, 60], text="pinch 10 K"),
            Annotation("region", x=[8, 10], y=[None, None], role="invalid"),
        ],
        info=["heat pump"],
    )


def _heatmap():
    return PlotDescription(
        kind="operating_map",
        x_axis=Axis("T cond", "°C"),
        y_axis=Axis("T evap", "°C", scale="log"),
        z_axis=Axis("COP"),
        series=[Series("COP", x=[30, 40, 50], y=[1, 10], z=[[4, 3, 2.5], [5, 4, 3]], kind="heatmap")],
    )


def _two_axes():
    return PlotDescription(
        kind="fitting_report", x_axis=Axis("T", "K"), y_axis=Axis("rho", "kg/m3"),
        y2_axis=Axis("deviation", "%"),
        series=[
            Series("data", x=[1.0, 2.0], y=[900.0, 880.0], kind="markers", slot=1),
            Series("deviation", x=[1.0, 2.0], y=[0.5, -0.4], kind="markers",
                   slot=2, secondary=True),
        ],
    )


DESCRIPTIONS = {"lines": _lines, "heatmap": _heatmap, "two axes": _two_axes}


@pytest.mark.parametrize("style", STYLES)
@pytest.mark.parametrize("kind", DESCRIPTIONS)
def test_matplotlib_smoke(kind, style):
    description = DESCRIPTIONS[kind]()
    ax = draw_matplotlib(description, style=style)
    assert to_hex(ax.get_facecolor()) == get_style(style).surface
    assert ax.get_xlabel() == description.x_axis.title
    assert ax.get_yscale() == description.y_axis.scale
    assert len(ax.findobj(OffsetImage)) == 1


@pytest.mark.parametrize("style", STYLES)
@pytest.mark.parametrize("kind", DESCRIPTIONS)
def test_plotly_smoke(kind, style):
    description = DESCRIPTIONS[kind]()
    figure = draw_plotly(description, style=style)
    assert figure.layout.paper_bgcolor == get_style(style).surface
    assert figure.layout.xaxis.title.text == description.x_axis.title
    assert len(figure.layout.images) == 1
    assert figure.layout.meta["tespy"]["kind"] == description.kind


def test_roles_decide_the_colors():
    style = get_style("tespy")
    lines = {line.get_label(): line for line in draw_matplotlib(_lines()).lines}
    assert to_hex(lines["hot side"].get_color()) == style.hot
    assert to_hex(lines["cold side"].get_color()) == style.cold
    traces = {t.name: t for t in draw_plotly(_lines()).data if t.name}
    assert traces["hot side"].line.color == style.hot
    assert traces["cold side"].line.color == style.cold


def test_logo_follows_switch_and_defaults():
    assert len(draw_matplotlib(_lines(), logo=False).findobj(OffsetImage)) == 0
    assert len(draw_plotly(_lines(), logo=False).layout.images) == 0
    settings.set_defaults(logo=False)
    assert len(draw_matplotlib(_lines()).findobj(OffsetImage)) == 0
    assert len(draw_plotly(_lines()).layout.images) == 0


def test_matplotlib_does_not_change_global_settings():
    before = dict(matplotlib.rcParams)
    draw_matplotlib(_lines(), style="tespy-dark")
    assert matplotlib.rcParams["axes.facecolor"] == before["axes.facecolor"]


def test_plotly_hover_shows_fields_and_references():
    trace = next(t for t in draw_plotly(_lines()).data if t.name == "hot side")
    assert "T = " in trace.hovertemplate
    assert "°C" in trace.hovertemplate
    assert trace.customdata[0][-1] == {"connection": "a"}


def test_secondary_axis():
    ax = draw_matplotlib(_two_axes())
    twins = [a for a in ax.figure.axes if a is not ax]
    assert [line.get_label() for line in twins[0].lines] == ["deviation"]
    figure = draw_plotly(_two_axes())
    deviation = next(t for t in figure.data if t.name == "deviation")
    assert deviation.yaxis == "y2"


def _crowded(corner):
    """Two series whose points sit in one corner of the plot."""
    x0, y0 = (0.9 if "right" in corner else 0.0), (0.9 if "upper" in corner else 0.0)
    points = [x0 + 0.01 * i for i in range(10)], [y0 + 0.01 * i for i in range(10)]
    return PlotDescription(
        kind="sweep", x_axis=Axis("x", range=[0, 1]), y_axis=Axis("y", range=[0, 1]),
        series=[
            Series("a", x=points[0], y=points[1], kind="markers", slot=0),
            Series("b", x=points[0], y=points[1], kind="markers", slot=1),
        ],
    )


def _corner_of_block(ax):
    ax.figure.canvas.draw()
    block = ax.findobj(AnchoredOffsetbox)[0]
    box = block.get_window_extent().transformed(ax.transAxes.inverted())
    x, y = (box.x0 + box.x1) / 2, (box.y0 + box.y1) / 2
    return f"{'upper' if y > 0.5 else 'lower'} {'right' if x > 0.5 else 'left'}"


@pytest.mark.parametrize("corner", ["lower right", "upper left"])
def test_logo_avoids_the_data_by_default(corner):
    assert _corner_of_block(draw_matplotlib(_crowded(corner))) != corner


def test_logo_location_overrides_the_automatic_corner():
    ax = draw_matplotlib(_crowded("lower left"), logo_location="lower left")
    assert _corner_of_block(ax) == "lower left"
    image = draw_plotly(_lines(), logo_location="upper left").layout.images[0]
    assert image.x < 0.5 and image.y > 0.5


def test_matplotlib_logo_has_its_width_at_any_resolution():
    for dpi in (72, 200):
        fig, ax = plt.subplots(dpi=dpi)
        draw_matplotlib(_lines(), ax=ax)
        fig.canvas.draw()
        image = ax.findobj(OffsetImage)[0]
        width_pt = image.get_window_extent().width * 72 / dpi
        assert width_pt == pytest.approx(60, rel=0.03)


def test_logo_right_of_the_plot():
    box = _corner_of_block(draw_matplotlib(_lines(), logo_location="right"))
    assert box == "upper right"
    ax = draw_matplotlib(_lines(), logo_location="right")
    ax.figure.canvas.draw()
    block = ax.findobj(AnchoredOffsetbox)[0]
    assert block.get_window_extent().transformed(ax.transAxes.inverted()).x0 > 1
    image = draw_plotly(_lines(), logo_location="right").layout.images[0]
    assert image.x > 1
