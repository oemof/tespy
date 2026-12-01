import base64
import importlib.util

import pytest

pytest.importorskip("matplotlib")

import numpy as np  # noqa: E402
from matplotlib import pyplot as plt  # noqa: E402
from matplotlib.offsetbox import OffsetImage  # noqa: E402

from tespy.plotting import draw_matplotlib  # noqa: E402
from tespy.plotting import get_style  # noqa: E402
from tespy.plotting.branding import _logo_aspect  # noqa: E402
from tespy.plotting.branding import _logo_data_uri  # noqa: E402
from tespy.plotting.branding import add_logo  # noqa: E402
from tespy.plotting.description import Axis  # noqa: E402
from tespy.plotting.description import PlotDescription  # noqa: E402
from tespy.plotting.description import Series  # noqa: E402

HAS_CAIROSVG = importlib.util.find_spec("cairosvg") is not None

SVG = (
    "<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 300 100' "
    "width='300' height='100'><rect width='300' height='100' fill='#00395B'/>"
    "</svg>"
)


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


@pytest.fixture
def png_logo(tmp_path):
    path = tmp_path / "company.png"
    plt.imsave(path, np.ones((40, 160, 4)))
    return path


@pytest.fixture
def svg_logo(tmp_path):
    path = tmp_path / "company.svg"
    path.write_text(SVG)
    return path


def _lines():
    return PlotDescription(
        kind="sweep", x_axis=Axis("x"), y_axis=Axis("y"),
        series=[Series("a", x=[0, 1], y=[0, 1]), Series("b", x=[0, 1], y=[1, 0], slot=1)],
    )


def test_style_accepts_a_logo_file(png_logo):
    style = get_style("tespy").derive("company", logo=png_logo)
    assert style.logo == str(png_logo)
    assert style.to_dict()["logo"] == str(png_logo)


def test_png_logo_in_matplotlib(png_logo):
    style = get_style("tespy").derive("company", logo=png_logo)
    _, ax = plt.subplots()
    add_logo(ax, style)
    image = ax.findobj(OffsetImage)[0].get_data()
    assert image.shape[:2] == (40, 160)


def test_png_logo_in_plotly(png_logo):
    pytest.importorskip("plotly")
    from tespy.plotting import draw_plotly

    style = get_style("tespy").derive("company", logo=png_logo)
    figure = draw_plotly(_lines(), style=style)
    sources = [image.source for image in figure.layout.images]
    assert any(source.startswith("data:image/png;base64,") for source in sources)


def test_jpg_logo(tmp_path):
    path = tmp_path / "company.jpg"
    plt.imsave(path, np.ones((30, 90, 3)))
    assert _logo_data_uri(path).startswith("data:image/jpeg;base64,")
    assert _logo_aspect(path) == pytest.approx(3)


def test_svg_logo_needs_no_rasterizer_in_plotly(svg_logo):
    uri = _logo_data_uri(svg_logo)
    assert uri.startswith("data:image/svg+xml;base64,")
    assert base64.b64decode(uri.split(",", 1)[1]).decode() == SVG
    assert _logo_aspect(svg_logo) == pytest.approx(3)


@pytest.mark.skipif(HAS_CAIROSVG, reason="cairosvg is installed")
def test_svg_logo_in_matplotlib_asks_for_cairosvg(svg_logo):
    style = get_style("tespy").derive("company", logo=svg_logo)
    with pytest.raises(ImportError, match="cairosvg"):
        draw_matplotlib(_lines(), style=style)


@pytest.mark.skipif(not HAS_CAIROSVG, reason="cairosvg is not installed")
def test_svg_logo_in_matplotlib(svg_logo):
    style = get_style("tespy").derive("company", logo=svg_logo)
    ax = draw_matplotlib(_lines(), style=style)
    image = ax.findobj(OffsetImage)[0].get_data()
    assert image.shape[1] / image.shape[0] == pytest.approx(3, rel=0.02)


def test_unknown_logo_format_names_the_supported_ones(tmp_path):
    path = tmp_path / "company.gif"
    path.write_bytes(b"GIF89a")
    with pytest.raises(ValueError, match="svg"):
        _logo_data_uri(path)


def test_dark_surface_decides_the_theme_not_the_logo(png_logo):
    dark = get_style("tespy-dark").derive("company dark", logo=png_logo)
    assert dark.dark
    assert not get_style("tespy").derive("company", logo=png_logo).dark


@pytest.mark.parametrize("plotly", [False, True])
def test_property_diagram_with_own_logo(heat_pump, png_logo, plotly):
    pytest.importorskip("coolplot")
    from tespy.plotting import plot_property_diagram
    from tespy.plotting import plot_property_diagram_plotly

    style = get_style("tespy").derive("company", logo=png_logo)
    if plotly:
        pytest.importorskip("plotly")
        figure = plot_property_diagram_plotly(heat_pump, "1", style=style)
        sources = [image.source for image in figure.layout.images]
        assert _logo_data_uri(png_logo) in sources
    else:
        ax = plot_property_diagram(heat_pump, "1", style=style)
        assert ax.figure.axes
