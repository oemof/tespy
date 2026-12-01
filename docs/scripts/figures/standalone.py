"""Figures without a tutorial script, one function per figure."""
from pathlib import Path

import CoolProp.CoolProp as CP
import numpy as np

from tespy.components import Compressor
from tespy.components import CycleCloser
from tespy.components import HeatExchanger
from tespy.components import SectionedHeatExchanger
from tespy.components import SimpleHeatExchanger
from tespy.components import Sink
from tespy.components import Source
from tespy.components import Valve
from tespy.connections import Connection
from tespy.networks import Network
from tespy.plotting import plot_characteristic
from tespy.plotting import plot_property_diagram
from tespy.plotting import plot_QT_diagram
from tespy.tools.characteristics import CharMap
from tespy.tools.characteristics import load_default_char

from . import job
from .common import new_figure
from .common import run_notebook
from .common import thumbnail

TEMPLATES = Path(__file__).parent / "templates"


@job("fluid_property_backends")
def fluid_property_backends(style):
    """Property diagram of an R290 heat pump drawn by CoolPlot."""
    nw = Network(iterinfo=False)
    nw.units.set_defaults(temperature="°C", pressure="bar")
    closer, compressor = CycleCloser("cycle closer"), Compressor("compressor")
    condenser, valve = SimpleHeatExchanger("condenser"), Valve("valve")
    evaporator = SimpleHeatExchanger("evaporator")
    c1 = Connection(closer, "out1", evaporator, "in1", label="1")
    c2 = Connection(evaporator, "out1", compressor, "in1", label="2")
    c3 = Connection(compressor, "out1", condenser, "in1", label="3")
    c4 = Connection(condenser, "out1", valve, "in1", label="4")
    c5 = Connection(valve, "out1", closer, "in1", label="5")
    nw.add_conns(c1, c2, c3, c4, c5)
    c2.set_attr(fluid={"R290": 1}, T_dew=0, td_dew=5, m=1)
    c4.set_attr(T_bubble=50, td_bubble=3)
    compressor.set_attr(eta_s=0.75)
    evaporator.set_attr(dp=0)
    condenser.set_attr(dp=0)
    nw.solve("design")
    nw.assert_convergence()
    ax = plot_property_diagram(nw, "1", "ph", logo=False, title="")
    return {"thumbnails/extend/fluid_property_backends": thumbnail(ax.figure)}


@job("characteristics")
def characteristics(style):
    """Default pressure ratio map of the turbo compressor."""
    compressor_map = load_default_char("TurboCompressor", "char_map_pr", "DEFAULT", CharMap)
    ax = plot_characteristic(compressor_map, logo=False, title="")
    return {"thumbnails/extend/characteristics": thumbnail(ax.figure)}


def _steam_condenser(heat_exchanger):
    """Superheated steam condensing and subcooling against water."""
    nw = Network(iterinfo=False)
    nw.units.set_defaults(temperature="°C", pressure="bar", heat="kW")
    c1 = Connection(Source("steam"), "out1", heat_exchanger, "in1", label="1")
    c2 = Connection(heat_exchanger, "out1", Sink("condensate"), "in1", label="2")
    d1 = Connection(Source("water in"), "out1", heat_exchanger, "in2", label="3")
    d2 = Connection(heat_exchanger, "out2", Sink("water out"), "in1", label="4")
    nw.add_conns(c1, c2, d1, d2)
    c1.set_attr(fluid={"water": 1}, p=10, T=250, m=1)
    c2.set_attr(T=150)
    d1.set_attr(fluid={"water": 1}, p=5, T=60)
    d2.set_attr(T=140)
    heat_exchanger.set_attr(dp1=0, dp2=0)
    nw.solve("design")
    nw.assert_convergence()
    return c1, c2, d1, d2


@job("sectioned_vs_heat_exchanger")
def sectioned_vs_heat_exchanger(style):
    """Q-T diagram of the sectioned heat exchanger with the straight lines a
    heat exchanger without sections assumes."""
    sectioned = SectionedHeatExchanger("condenser")
    _steam_condenser(sectioned)
    ax = plot_QT_diagram(sectioned, logo=False, title="")
    # the boundaries of all sections are too dense for a thumbnail
    for line in list(ax.lines):
        if line.get_linestyle() == "None":
            line.remove()
    c1, c2, d1, d2 = _steam_condenser(HeatExchanger("condenser"))
    Q = [0, abs(c1.m.val_SI * (c1.h.val_SI - c2.h.val_SI)) / 1e3]
    ax.plot(Q, [c2.T.val, c1.T.val], color=style.muted, linestyle="--")
    ax.plot(Q, [d1.T.val, d2.T.val], color=style.muted, linestyle="--")
    return {
        "thumbnails/how_to_guides/SectionedHeatExchanger_vs_HeatExchanger": thumbnail(ax.figure)
    }


@job("zeotropic_heat_pump")
def zeotropic_heat_pump(style):
    """Temperature glide of a zeotropic mixture condensing against water,
    and the constant condensation temperature of a pure fluid."""
    state = CP.AbstractState("HEOS", "R32&R134a")
    state.set_mass_fractions([0.2, 0.8])
    quality = np.linspace(1, 0, 40)
    T, h = [], []
    for q in quality:
        state.update(CP.PQ_INPUTS, 20e5, q)
        T.append(state.T() - 273.15)
        h.append(state.hmass())
    heat = (h[0] - np.array(h)) / (h[0] - h[-1])
    fig, ax = new_figure()
    # counter flow: the refrigerant enters where the water leaves
    ax.plot(1 - heat, T, color=style.hot)
    ax.plot([0, 1], [T[-1] - 8, T[0] - 4], color=style.cold)
    mean = (T[0] + T[-1]) / 2
    ax.plot([0, 1], [mean, mean], color=style.hot, linestyle="--", alpha=0.6)
    return {"thumbnails/how_to_guides/zeotropic_heat_pump": thumbnail(fig)}


@job("co2_cycle")
def co2_cycle(style):
    """COP over the gas cooler pressure of the CO2 booster system."""
    names = run_notebook("model_library/co2_cycle.ipynb")
    sweep, log = names["sweep"], names["log"]
    best = log.loc[log["COP"].idxmax()]
    fig, ax = new_figure()
    ax.plot(sweep["gas_cooler_pressure_bar"], sweep["COP"], color=style.muted)
    ax.scatter(
        log["gas_cooler_pressure_bar"], log["COP"],
        c=log["receiver_pressure_bar"], cmap=style.colormap("scale")
    )
    ax.plot(
        best["gas_cooler_pressure_bar"], best["COP"], "*", color=style.hot,
        markersize=15
    )
    return {"thumbnails/model_library/co2_cycle": thumbnail(fig)}


@job("heat_pump_partload")
def heat_pump_partload(style):
    """Isentropic efficiency map of the compressor with the design point."""
    names = run_notebook("model_library/heat_pump_partload.ipynb")
    T_evap, T_cond = names["T_evap"], names["T_cond"]
    eta_s = names["calc_EN12900"](
        names["interpolate_polys"](names["eta_s_polys"], names["F_DESIGN"]),
        T_evap, T_cond
    )
    design = names["results_map"]
    fig, ax = new_figure()
    filled = ax.contourf(T_evap, T_cond, eta_s, levels=12, cmap=style.colormap())
    ax.contour(
        T_evap, T_cond, eta_s, levels=filled.levels, colors=style.surface,
        linewidths=0.6
    )
    ax.plot(
        design["evaporation temperature"], design["condensation temperature"],
        "*", color=style.hot, markeredgecolor=style.surface, markersize=16
    )
    ax.grid(False)
    return {"thumbnails/model_library/heat_pump_partload": thumbnail(fig)}


#: Colors of the drawing templates and the style roles that replace them.
TEMPLATE_COLORS = {
    "#2a5adf": "cold",
    "#b30000": "hot",
    "#bf0000": "hot",
    "#5a5c63": "ink_secondary",
}


@job("modeling_concept")
def modeling_concept(style):
    """Flowsheet of the modeling concept, drawn in Inkscape, in the colors
    of the style: connections cold, components hot, network frame text."""
    drawing = (TEMPLATES / "modeling_concept.svg").read_text(encoding="utf-8")
    for color, role in TEMPLATE_COLORS.items():
        drawing = drawing.replace(color, getattr(style, role))
    Path("modeling_concept.svg").write_text(drawing, encoding="utf-8")
    return {"basics/modeling_concept": "modeling_concept.svg"}
