import numpy as np
import pytest
from matplotlib.colors import to_hex

from tespy.plotting import plot_QT_diagram
from tespy.plotting import plot_QT_diagram_plotly
from tespy.plotting import qt_diagram_data
from tespy.plotting.style import get_style


def _series(description, role, kind):
    return [s for s in description.series if s.role == role and s.kind == kind]


def test_condenser_curves_span_the_inlet_and_outlet_states(heat_pump):
    condenser = heat_pump.get_comp("condenser")
    description = qt_diagram_data(condenser)
    assert description.kind == "qt_diagram"
    hot = _series(description, "hot", "line")[0]
    cold = _series(description, "cold", "line")[0]
    assert max(hot.y) == pytest.approx(heat_pump.get_conn("2").T.val)
    assert min(hot.y) == pytest.approx(heat_pump.get_conn("3").T.val)
    assert min(cold.y) == pytest.approx(heat_pump.get_conn("w1").T.val)
    assert max(cold.y) == pytest.approx(heat_pump.get_conn("w2").T.val)
    assert max(hot.x) == pytest.approx(abs(condenser.Q.val))


def test_units_are_network_units(heat_pump):
    description = qt_diagram_data(heat_pump.get_comp("condenser"))
    assert description.x_axis.unit == "kW"
    assert description.y_axis.unit == "°C"


def test_moving_boundary_sections_are_marked(heat_pump):
    condenser = heat_pump.get_comp("condenser")
    markers = _series(qt_diagram_data(condenser), "hot", "markers")[0]
    np.testing.assert_allclose(markers.x, condenser.Q_sections.val, atol=1e-9)


def _assert_drawn_at_the_sections(component):
    """Lines and markers show what the model computes: the points of its
    sections, nothing in between."""
    description = qt_diagram_data(component)
    for role, temperatures in (("hot", component.T_hot_sections.val), ("cold", component.T_cold_sections.val)):
        for kind in ("line", "markers"):
            series = _series(description, role, kind)[0]
            np.testing.assert_allclose(series.x, component.Q_sections.val, atol=1e-9)
            np.testing.assert_allclose(series.y, temperatures, atol=1e-9)


def test_plain_heat_exchanger_shows_only_inlet_and_outlet(heat_pump):
    evaporator = heat_pump.get_comp("evaporator")
    assert len(evaporator.Q_sections.val) == 2
    _assert_drawn_at_the_sections(evaporator)


def test_moving_boundary_shows_its_zone_boundaries(heat_pump):
    condenser = heat_pump.get_comp("condenser")
    assert len(condenser.Q_sections.val) > 2
    _assert_drawn_at_the_sections(condenser)


def test_sectioned_heat_exchanger_shows_all_sections():
    from tespy.components import SectionedHeatExchanger
    from tespy.components import Sink
    from tespy.components import Source
    from tespy.connections import Connection
    from tespy.networks import Network

    nw = Network(iterinfo=False)
    nw.units.set_defaults(temperature="°C", pressure="bar", heat="kW")
    heat_exchanger = SectionedHeatExchanger("condenser")
    c1 = Connection(Source("steam"), "out1", heat_exchanger, "in1", label="1")
    c2 = Connection(heat_exchanger, "out1", Sink("condensate"), "in1", label="2")
    d1 = Connection(Source("water in"), "out1", heat_exchanger, "in2", label="3")
    d2 = Connection(heat_exchanger, "out2", Sink("water out"), "in1", label="4")
    nw.add_conns(c1, c2, d1, d2)
    c1.set_attr(fluid={"water": 1}, p=10, T=250, m=1)
    c2.set_attr(T=150)
    d1.set_attr(fluid={"water": 1}, p=5, T=60)
    d2.set_attr(T=140)
    heat_exchanger.set_attr(dp1=0, dp2=0, num_sections=20)
    nw.solve("design")
    # 20 sections and the phase boundaries of the steam
    assert len(heat_exchanger.Q_sections.val) > 21
    _assert_drawn_at_the_sections(heat_exchanger)


def test_pinch_is_annotated(heat_pump):
    condenser = heat_pump.get_comp("condenser")
    description = qt_diagram_data(condenser)
    pinch = next(a for a in description.annotations if a.kind == "segment")
    assert pinch.y[1] - pinch.y[0] == pytest.approx(condenser.td_pinch.val, abs=1e-6)
    assert "pinch" in pinch.text


def test_hover_fields_and_references(heat_pump):
    hot = _series(qt_diagram_data(heat_pump.get_comp("condenser")), "hot", "line")[0]
    assert {"Q", "T hot", "T cold", "ΔT"} <= set(hot.fields)
    assert hot.reference == {"component": "condenser", "side": "hot"}


def test_composite_of_two_heat_exchangers(heat_pump):
    condenser = heat_pump.get_comp("condenser")
    evaporator = heat_pump.get_comp("evaporator")
    description = qt_diagram_data([condenser, evaporator])
    hot = _series(description, "hot", "line")
    assert len(hot) == 2
    total = abs(condenser.Q.val) + abs(evaporator.Q.val)
    assert max(hot[1].x) == pytest.approx(total)
    boundary = next(a for a in description.annotations if a.kind == "vline")
    assert boundary.x[0] == pytest.approx(abs(condenser.Q.val))


def test_other_components_raise(heat_pump):
    with pytest.raises(TypeError, match="HeatExchanger"):
        qt_diagram_data(heat_pump.get_comp("compressor"))


def test_matplotlib_plot(heat_pump):
    ax = plot_QT_diagram(heat_pump.get_comp("condenser"))
    colors = {to_hex(line.get_color()) for line in ax.lines}
    assert get_style().hot in colors
    assert get_style().cold in colors


def test_plotly_plot(heat_pump):
    figure = plot_QT_diagram_plotly(heat_pump.get_comp("condenser"))
    hot = next(t for t in figure.data if t.meta["role"] == "hot")
    assert "ΔT = " in hot.hovertemplate
    assert hot.customdata[0][-1] == {"component": "condenser", "side": "hot"}
