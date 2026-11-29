import numpy as np
import pytest
from matplotlib.offsetbox import OffsetImage

from tespy.plotting import fitting_report_data
from tespy.plotting import plot_fitting_report
from tespy.plotting import plot_fitting_report_plotly
from tespy.tools.fluid_properties.wrappers import CoolPropWrapper
from tespy.tools.fluid_properties.wrappers import IncompressibleFluidWrapper

T = np.array([280.0, 300.0, 320.0, 340.0, 360.0, 380.0])
DATA = {
    "heat_capacity_data": np.array([1900.0, 1950.0, 2010.0, 2050.0, 2110.0, 2150.0]),
    "density_data": np.array([880.0, 867.0, 853.0, 841.0, 827.0, 815.0]),
    "viscosity_data": np.array([0.05, 0.02, 0.009, 0.0048, 0.0029, 0.0019]),
    "conductivity_data": np.array([0.135, 0.133, 0.132, 0.13, 0.128, 0.127]),
}
PROPERTIES = ["heat capacity", "density", "viscosity", "thermal conductivity"]


@pytest.fixture
def oil():
    return IncompressibleFluidWrapper("oil", temperature_data=T, **DATA)


def _series(description, name):
    return next(s for s in description.series if s.name == name)


def test_one_panel_per_property_and_one_for_the_deviation(oil):
    report = fitting_report_data(oil)
    assert list(report) == PROPERTIES + ["deviation"]
    assert all(d.kind == "fitting_report" for d in report.values())


def test_property_panel_shows_data_and_fit(oil):
    description = fitting_report_data(oil)["density"]
    data = _series(description, "data")
    np.testing.assert_allclose(data.x, T)
    np.testing.assert_allclose(data.y, DATA["density_data"])
    fit = _series(description, "fit")
    assert fit.kind == "line" and len(fit.x) == 100
    assert fit.x[0] == pytest.approx(T[0]) and fit.x[-1] == pytest.approx(T[-1])
    np.testing.assert_allclose(fit.y, oil.d_pT(None, np.asarray(fit.x)))
    assert description.x_axis.unit == "K"
    assert description.y_axis.unit == "kg/m3"


def test_viscosity_is_on_a_log_axis(oil):
    assert fitting_report_data(oil)["viscosity"].y_axis.scale == "log"


def test_data_points_hover_with_the_deviation(oil):
    data = _series(fitting_report_data(oil)["heat capacity"], "data")
    assert data.units["deviation"] == "%"
    fitted = oil._cp_pT(oil._p_ref, T)
    expected = (fitted - DATA["heat_capacity_data"]) / DATA["heat_capacity_data"] * 100
    np.testing.assert_allclose(data.fields["deviation"], expected)


def test_deviation_panel_has_one_series_per_property(oil):
    description = fitting_report_data(oil)["deviation"]
    named = [s for s in description.series if s.show_legend]
    assert [s.name for s in named] == PROPERTIES
    # deviations are points of the data: the color of the data, a marker
    # per property
    data = _series(fitting_report_data(oil)["density"], "data")
    assert {s.slot for s in named} == {data.slot}
    assert all(s.kind == "markers" for s in named)
    assert len({s.marker for s in named}) == len(named)
    viscosity = _series(description, "viscosity")
    fitted = oil.viscosity_pT(None, T)
    expected = (fitted - DATA["viscosity_data"]) / DATA["viscosity_data"] * 100
    np.testing.assert_allclose(viscosity.y, expected)
    assert description.y_axis.unit == "%"
    zero = next(s for s in description.series if not s.show_legend)
    assert set(zero.y) == {0.0}


def test_property_without_data_is_left_out():
    data = {k: v for k, v in DATA.items() if k != "conductivity_data"}
    oil = IncompressibleFluidWrapper("oil", temperature_data=T, **data)
    report = fitting_report_data(oil)
    assert "thermal conductivity" not in report
    assert [s.name for s in report["deviation"].series if s.show_legend] == PROPERTIES[:3]


def test_units_are_converted(oil):
    report = fitting_report_data(oil, units={
        "temperature": "degC", "heat_capacity": "kJ/kg/K", "viscosity": "mPa*s"
    })
    capacity = report["heat capacity"]
    np.testing.assert_allclose(_series(capacity, "data").x, T - 273.15)
    np.testing.assert_allclose(_series(capacity, "data").y, DATA["heat_capacity_data"] / 1e3)
    assert capacity.x_axis.unit == "°C"
    assert capacity.y_axis.unit == "kJ/kg/K"
    np.testing.assert_allclose(_series(report["viscosity"], "data").y, DATA["viscosity_data"] * 1e3)
    # the deviation does not depend on the units
    np.testing.assert_allclose(
        _series(report["deviation"], "density").y,
        _series(fitting_report_data(oil)["deviation"], "density").y
    )


def test_unknown_unit_key_raises(oil):
    with pytest.raises(KeyError, match="heatcapacity"):
        fitting_report_data(oil, units={"heatcapacity": "kJ/kg/K"})


def test_wrapper_without_data_raises():
    with pytest.raises(TypeError, match="fitted to data"):
        fitting_report_data(CoolPropWrapper("water"))


def test_matplotlib_report(oil):
    axes = plot_fitting_report(oil)
    assert len(axes) == 5
    figure = axes[0].figure
    assert len(figure.findobj(OffsetImage)) == 1
    assert axes[2].get_yscale() == "log"
    assert all(ax.get_title(loc="left") for ax in axes)


def test_matplotlib_report_into_given_axes(oil):
    from matplotlib import pyplot as plt
    _, given = plt.subplots(1, 5)
    assert list(plot_fitting_report(oil, axes=given)) == list(given)
    with pytest.raises(ValueError, match="5"):
        plot_fitting_report(oil, axes=given[:3])


def test_plotly_report(oil):
    figure = plot_fitting_report_plotly(oil)
    assert len(figure.layout.images) == 1
    titles = [a.text for a in figure.layout.annotations]
    assert all(title in titles for title in PROPERTIES + ["deviation"])
    # the viscosity panel is the third subplot
    assert figure.layout.yaxis3.type == "log"
    data = [t for t in figure.data if t.name == "data"]
    assert len(data) == 4
    assert sum(bool(t.showlegend) for t in data) == 1
    assert "deviation = " in data[0].hovertemplate


def test_old_report_method_is_deprecated(oil):
    with pytest.warns(FutureWarning, match="0.14"):
        oil.get_fitting_report()


def test_matplotlib_deviation_markers(oil):
    from matplotlib.colors import to_hex

    from tespy.plotting.style import MARKERS
    from tespy.plotting.style import get_style

    style = get_style("tespy")
    deviation = plot_fitting_report(oil)[-1]
    points = [line for line in deviation.lines if line.get_label() in PROPERTIES]
    assert {to_hex(line.get_color()) for line in points} == {style.color(1)}
    assert {line.get_linestyle() for line in points} == {"None"}
    assert [line.get_marker() for line in points] == [MARKERS[m] for m in list(MARKERS)[:4]]


def test_plotly_deviation_markers(oil):
    style_color = __import__("tespy.plotting.style", fromlist=["get_style"]).get_style("tespy").color(1)
    figure = plot_fitting_report_plotly(oil)
    points = [t for t in figure.data if t.name in PROPERTIES]
    assert {t.mode for t in points} == {"markers"}
    assert {t.marker.color for t in points} == {style_color}
    assert len({t.marker.symbol for t in points}) == 4
