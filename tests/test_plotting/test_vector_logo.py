"""matplotlib draws the TESPy logo as vector paths."""
import base64
import io

import matplotlib
import pytest

matplotlib.use("Agg")

from matplotlib import pyplot as plt  # noqa: E402
from matplotlib.image import imread  # noqa: E402

from tespy.plotting import get_style  # noqa: E402
from tespy.plotting import plot_property_diagram  # noqa: E402
from tespy.plotting import plot_tespy_logo  # noqa: E402
from tespy.plotting.branding import add_logo  # noqa: E402


def _svg(figure):
    buffer = io.StringIO()
    figure.savefig(buffer, format="svg", dpi=100)
    return buffer.getvalue()


def _logo_svg(style=None):
    figure, ax = plt.subplots()
    add_logo(ax, style)
    return _svg(figure)


def test_vector_output_draws_the_logo_as_paths():
    svg = _logo_svg()
    assert "<image" not in svg
    # the ring of the logo
    assert "stroke: #1f567d" in svg


def test_vector_output_embeds_a_raster_logo_with_all_pixels(tmp_path):
    path = tmp_path / "company.png"
    plt.imsave(path, [[(1.0, 0.0, 0.0, 1.0)] * 400] * 100)
    svg = _logo_svg(get_style("tespy").derive("raster logo", logo=path))
    encoded = svg.split('xlink:href="data:image/png;base64,')[1].split('"')[0]
    assert imread(io.BytesIO(base64.b64decode(encoded))).shape[1] == 400


def test_matplotlib_diagram_draws_the_logo_as_paths(heat_pump):
    svg = _svg(plot_property_diagram(heat_pump, "1").figure)
    assert "<image" not in svg
    assert "stroke: #1f567d" in svg


@pytest.mark.parametrize("variant", ["light", "dark"])
@pytest.mark.parametrize("text", [True, False])
def test_logo_figure_has_the_same_margin_on_all_sides(variant, text):
    figure = plot_tespy_logo(variant, text).figure
    assert figure.get_size_inches()[0] == pytest.approx(4)
    assert "<image" not in _svg(figure)
    buffer = io.BytesIO()
    figure.savefig(buffer, dpi=150, facecolor="#808080")
    image = imread(io.BytesIO(buffer.getvalue()))[..., :3]
    ink = abs(image - image[0, 0]).max(axis=2) > 0.1
    columns, rows = ink.any(axis=0).nonzero()[0], ink.any(axis=1).nonzero()[0]
    margins = [columns[0], ink.shape[1] - 1 - columns[-1], rows[0], ink.shape[0] - 1 - rows[-1]]
    assert max(margins) - min(margins) <= 2


def test_logo_figure_without_the_lettering():
    assert len(plot_tespy_logo(text=False).patches) < len(plot_tespy_logo().patches)


def test_logo_figure_keeps_its_shape_in_a_resized_window():
    ax = plot_tespy_logo(text=False)
    ax.figure.set_size_inches(8, 3)
    ax.figure.canvas.draw()
    (x0, y0), (x1, y1) = ax.transData.transform([(0, 0), (100, 100)])
    assert x1 - x0 == pytest.approx(y1 - y0)


def test_logo_figure_of_unknown_variant_raises():
    with pytest.raises(ValueError, match="light"):
        plot_tespy_logo("blue")

