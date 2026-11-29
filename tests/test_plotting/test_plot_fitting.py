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


def test_one_panel_per_property(oil):
    report = fitting_report_data(oil)
    assert list(report) == PROPERTIES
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


def test_deviation_is_in_the_same_panel_on_a_second_axis(oil):
    description = fitting_report_data(oil)["viscosity"]
    deviation = _series(description, "deviation")
    assert deviation.secondary and deviation.kind == "markers"
    # a third color next to the fit and the data
    slots = {s.name: s.slot for s in description.series}
    assert len({slots["fit"], slots["data"], slots["deviation"]}) == 3
    fitted = oil.viscosity_pT(None, T)
    expected = (fitted - DATA["viscosity_data"]) / DATA["viscosity_data"] * 100
    np.testing.assert_allclose(deviation.y, expected)
    assert description.y2_axis.unit == "%"
    assert not _series(description, "data").secondary


def test_viscosity_is_on_a_log_axis(oil):
    assert fitting_report_data(oil)["viscosity"].y_axis.scale == "log"


def test_data_points_hover_with_the_deviation(oil):
    data = _series(fitting_report_data(oil)["heat capacity"], "data")
    assert data.units["deviation"] == "%"
    fitted = oil._cp_pT(oil._p_ref, T)
    expected = (fitted - DATA["heat_capacity_data"]) / DATA["heat_capacity_data"] * 100
    np.testing.assert_allclose(data.fields["deviation"], expected)


def test_property_without_data_is_left_out():
    data = {k: v for k, v in DATA.items() if k != "conductivity_data"}
    oil = IncompressibleFluidWrapper("oil", temperature_data=T, **data)
    assert list(fitting_report_data(oil)) == PROPERTIES[:3]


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
        _series(report["density"], "deviation").y,
        _series(fitting_report_data(oil)["density"], "deviation").y
    )


def test_unknown_unit_key_raises(oil):
    with pytest.raises(KeyError, match="heatcapacity"):
        fitting_report_data(oil, units={"heatcapacity": "kJ/kg/K"})


def test_wrapper_without_data_raises():
    with pytest.raises(TypeError, match="fitted to data"):
        fitting_report_data(CoolPropWrapper("water"))


def test_matplotlib_report(oil):
    from matplotlib.colors import to_hex

    from tespy.plotting.style import get_style

    axes = plot_fitting_report(oil)
    assert len(axes) == 4
    figure = axes[0].figure
    assert len(figure.findobj(OffsetImage)) == 1
    assert axes[2].get_yscale() == "log"
    assert all(ax.get_title(loc="left") for ax in axes)
    # every panel has its deviation on a twin axis on the right
    twins = [a for a in figure.axes if a not in axes and a.get_visible()]
    assert len(twins) == 4
    for twin in twins:
        assert twin.get_ylabel() == "deviation in %"
        colors = {to_hex(line.get_color()) for line in twin.lines}
        assert colors == {get_style("tespy").color(2)}


def test_matplotlib_report_into_given_axes(oil):
    from matplotlib import pyplot as plt
    _, given = plt.subplots(1, 4)
    assert list(plot_fitting_report(oil, axes=given)) == list(given)
    with pytest.raises(ValueError, match="4"):
        plot_fitting_report(oil, axes=given[:3])


def test_plotly_report(oil):
    from tespy.plotting.style import get_style

    figure = plot_fitting_report_plotly(oil)
    assert len(figure.layout.images) == 1
    titles = [a.text for a in figure.layout.annotations]
    assert all(title in titles for title in PROPERTIES)
    data = [t for t in figure.data if t.name == "data"]
    deviation = [t for t in figure.data if t.name == "deviation"]
    assert len(data) == 4 and len(deviation) == 4
    assert sum(bool(t.showlegend) for t in data) == 1
    assert sum(bool(t.showlegend) for t in deviation) == 1
    assert "deviation = " in data[0].hovertemplate
    assert {t.marker.color for t in deviation} == {get_style("tespy").color(2)}
    # the deviation of a panel is on its own axis, the viscosity on a log axis
    assert all(d.yaxis != p.yaxis for d, p in zip(deviation, data))
    viscosity_axis = "yaxis" + data[2].yaxis[1:]
    assert figure.layout[viscosity_axis].type == "log"
    deviation_axis = "yaxis" + deviation[0].yaxis[1:]
    assert figure.layout[deviation_axis].title.text == "deviation in %"


def test_old_report_method_is_deprecated(oil):
    with pytest.warns(FutureWarning, match="0.14"):
        oil.get_fitting_report()
