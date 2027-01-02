"""Figures without a tutorial script, one function per figure."""
import json
import os
from pathlib import Path
from xml.etree import ElementTree

import CoolProp.CoolProp as CP
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.patches import FancyArrowPatch

from tespy import __datapath__
from tespy.components import Compressor
from tespy.components import CycleCloser
from tespy.components import HeatExchanger
from tespy.components import Motor
from tespy.components import MovingBoundaryHeatExchanger
from tespy.components import PowerSource
from tespy.components import Pump
from tespy.components import SectionedHeatExchanger
from tespy.components import SimpleHeatExchanger
from tespy.components import Sink
from tespy.components import Source
from tespy.components import Valve
from tespy.connections import Connection
from tespy.connections import PowerConnection
from tespy.networks import Network
from tespy.plotting import draw_matplotlib
from tespy.plotting import incidence_matrix_data
from tespy.plotting import plot_characteristic
from tespy.plotting import plot_property_diagram
from tespy.plotting import plot_QT_diagram
from tespy.tools.characteristics import CharLine
from tespy.tools.characteristics import CharMap
from tespy.tools.characteristics import load_default_char

from . import job
from .common import THUMBNAIL_SIZE
from .common import new_figure
from .common import run_notebook
from .common import thumbnail


@job("fluid_property_backends")
def fluid_property_backends(style):
    """Saturation dome of propane from two equations of state."""
    fig, ax = new_figure()
    for (back_end, linestyle), slot in zip((("HEOS", "-"), ("PR", "--")), (0, 1)):
        state = CP.AbstractState(back_end, "Propane")
        temperatures = np.linspace(200, state.T_critical() - 0.5, 80)
        dome = {0: [], 1: []}
        for T in temperatures:
            for quality in dome:
                state.update(CP.QT_INPUTS, quality, T)
                dome[quality].append(state.smass())
        s = dome[0] + dome[1][::-1]
        T = list(temperatures) + list(temperatures[::-1])
        ax.plot(s, T, color=style.color(slot), linestyle=linestyle)
    return {"thumbnails/extend/fluid_property_backends": thumbnail(fig)}


def _r290_heat_pump():
    """Simple R290 heat pump cycle."""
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
    return nw


@job("fluid_property_libraries", prepare=_r290_heat_pump)
def fluid_property_libraries(nw, style):
    """Property diagram of an R290 heat pump drawn by CoolPlot."""
    ax = plot_property_diagram(nw, "1", "ph", logo=False, title="")
    return {"thumbnails/extend/custom_eos": thumbnail(ax.figure)}


@job("characteristics")
def characteristics(style):
    """Default pressure ratio map of the turbo compressor."""
    compressor_map = load_default_char("TurboCompressor", "char_map_pr", "DEFAULT", CharMap)
    ax = plot_characteristic(compressor_map, logo=False, title="")
    return {"thumbnails/extend/characteristics": thumbnail(ax.figure)}


@job("data_characteristics")
def data_characteristics(style):
    """Default characteristic lines and maps of the tespy.data module, as
    referenced by docs/api/data.rst (docs/scripts/generate_tespy_data_module.py)."""
    figures = {}
    for kind, cls in (("line", CharLine), ("map", CharMap)):
        with open(Path(__datapath__) / f"char_{kind}s.json", encoding="utf-8") as f:
            data = json.load(f)
        for component, parameters in data.items():
            for parameter, characteristics in parameters.items():
                for name, values in characteristics.items():
                    arrays = {key: values[key] for key in ("x", "y", "z") if key in values}
                    title = f'Characteristic {kind} "{name}" for parameter "{parameter}"'
                    ax = plot_characteristic(cls(**arrays), title=title, logo=False)
                    target = f"{component}_{parameter}_{name}".replace(" ", "_")
                    figures[Path("api", "_images", "characteristics", target)] = ax.figure
    return figures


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


def _sectioned_and_plain_condenser():
    sectioned = SectionedHeatExchanger("condenser")
    _steam_condenser(sectioned)
    c1, c2, d1, d2 = _steam_condenser(HeatExchanger("condenser"))
    Q = [0, abs(c1.m.val_SI * (c1.h.val_SI - c2.h.val_SI)) / 1e3]
    return sectioned, Q, [c2.T.val, c1.T.val], [d1.T.val, d2.T.val]


@job("sectioned_vs_heat_exchanger", prepare=_sectioned_and_plain_condenser)
def sectioned_vs_heat_exchanger(data, style):
    """Q-T diagram of the sectioned heat exchanger with the straight lines a
    heat exchanger without sections assumes."""
    sectioned, Q, T_hot, T_cold = data
    ax = plot_QT_diagram(sectioned, logo=False, title="")
    # the boundaries of all sections are too dense for a thumbnail
    for line in list(ax.lines):
        if line.get_linestyle() == "None":
            line.remove()
    ax.plot(Q, T_hot, color=style.muted, linestyle="--")
    ax.plot(Q, T_cold, color=style.muted, linestyle="--")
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


def _co2_cycle_results():
    names = run_notebook("model_library/co2_cycle.ipynb")
    return names["sweep"], names["log"]


@job("co2_cycle", prepare=_co2_cycle_results)
def co2_cycle(data, style):
    """COP over the gas cooler pressure of the CO2 booster system."""
    sweep, log = data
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


def _partload_map():
    names = run_notebook("model_library/heat_pump_partload.ipynb")
    T_evap, T_cond = names["T_evap"], names["T_cond"]
    eta_s = names["calc_EN12900"](
        names["interpolate_polys"](names["eta_s_polys"], names["F_DESIGN"]),
        T_evap, T_cond
    )
    return T_evap, T_cond, eta_s, names["results_map"]


@job("heat_pump_partload", prepare=_partload_map)
def heat_pump_partload(data, style):
    """Isentropic efficiency map of the compressor with the design point."""
    T_evap, T_cond, eta_s, design = data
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


def _heat_pump_with_internal_heat_exchanger():
    """R290 heat pump with an internal heat exchanger and pumps in the water
    circuits of heat source and heat sink and a motor driving the
    compressor: ten equations in small blocks and one coupled block."""
    nw = Network(iterinfo=False)
    nw.units.set_defaults(temperature="°C", pressure="bar", heat="kW")
    closer, compressor = CycleCloser("cycle closer"), Compressor("compressor")
    valve = Valve("valve")
    condenser = MovingBoundaryHeatExchanger("condenser")
    evaporator = MovingBoundaryHeatExchanger("evaporator")
    internal = HeatExchanger("internal heat exchanger")
    sink_pump, source_pump = Pump("sink pump"), Pump("source pump")
    c1 = Connection(closer, "out1", condenser, "in1", label="1")
    c2 = Connection(condenser, "out1", internal, "in1", label="2")
    c3 = Connection(internal, "out1", valve, "in1", label="3")
    c4 = Connection(valve, "out1", evaporator, "in2", label="4")
    c5 = Connection(evaporator, "out2", internal, "in2", label="5")
    c6 = Connection(internal, "out2", compressor, "in1", label="6")
    c7 = Connection(compressor, "out1", closer, "in1", label="7")
    a0 = Connection(Source("sink in"), "out1", sink_pump, "in1", label="a0")
    a1 = Connection(sink_pump, "out1", condenser, "in2", label="a1")
    a2 = Connection(condenser, "out2", Sink("sink out"), "in1", label="a2")
    b0 = Connection(Source("source in"), "out1", source_pump, "in1", label="b0")
    b1 = Connection(source_pump, "out1", evaporator, "in1", label="b1")
    b2 = Connection(evaporator, "out1", Sink("source out"), "in1", label="b2")
    nw.add_conns(c1, c2, c3, c4, c5, c6, c7, a0, a1, a2, b0, b1, b2)
    motor = Motor("motor")
    e1 = PowerConnection(PowerSource("grid"), "power", motor, "power_in", label="e1")
    e2 = PowerConnection(motor, "power_out", compressor, "power", label="e2")
    nw.add_conns(e1, e2)
    motor.set_attr(eta=0.95)
    condenser.set_attr(dp1=0, dp2=0, Q=-1e3, td_pinch=5)
    evaporator.set_attr(dp1=0, dp2=0)
    internal.set_attr(dp1=0, dp2=0)
    compressor.set_attr(eta_s=0.8)
    sink_pump.set_attr(eta_s=0.7)
    source_pump.set_attr(eta_s=0.7)
    c1.set_attr(fluid={"R290": 1})
    c2.set_attr(td_bubble=2)
    c5.set_attr(T_dew=5, td_dew=2)
    c6.set_attr(td_dew=10)
    a0.set_attr(fluid={"water": 1}, p=1, T=50)
    a1.set_attr(p=2)
    a2.set_attr(T=65)
    b0.set_attr(fluid={"water": 1}, p=1, T=15)
    b1.set_attr(p=2)
    b2.set_attr(T=10)
    nw.solve("design")
    nw.assert_convergence()
    return nw


@job("solver", prepare=_heat_pump_with_internal_heat_exchanger)
def solver(nw, style):
    """Incidence matrix of a small heat pump and its block lower triangular
    form, with an arrow in between."""
    fig = plt.figure(figsize=THUMBNAIL_SIZE)
    for position, block_order in (([0.0, 0.05, 0.45, 0.9], False), ([0.55, 0.05, 0.45, 0.9], True)):
        draw_matplotlib(
            incidence_matrix_data(nw, block_order=block_order),
            ax=fig.add_axes(position), logo=False
        )
    fig.add_artist(FancyArrowPatch(
        (0.475, 0.5), (0.525, 0.5), transform=fig.transFigure,
        arrowstyle="-|>", mutation_scale=12, linewidth=2, color=style.muted
    ))
    return {"thumbnails/building_blocks/solver": thumbnail(fig, axis_lines=False)}


#: Flowsheets of the literature benchmark shown in its thumbnail, by row.
BENCHMARK_FLOWSHEETS = (
    (
        "zeotropic_heat_pump/flowsheet_heat_pump",
        "kalina/flowsheet_unterhaching",
        "cgam/flowsheet_cgam",
        "sco2_recompression/flowsheet_recompression",
    ),
    (
        "brayton_heat_pump/flowsheet_intercooled_reheated",
        "orc_kirchstockach/flowsheet_kirchstockach",
        "ptes/flowsheet_ptes",
        "trigeneration/flowsheet_absorption_chiller",
    ),
)


@job("literature_benchmark")
def literature_benchmark(style):
    """Mosaic of flowsheets of the TESPy literature benchmark without their
    labels. Needs a checkout of https://github.com/fwitte/tespy-literature-benchmark
    in the environment variable :code:`TESPY_LITERATURE_BENCHMARK` and is
    skipped without it."""
    checkout = os.environ.get("TESPY_LITERATURE_BENCHMARK")
    if checkout is None:
        return {}
    svg = "http://www.w3.org/2000/svg"
    ElementTree.register_namespace("", svg)
    suffix = "_darkmode" if style.dark else ""
    width, gap = 600, 12
    mosaic = ElementTree.Element(f"{{{svg}}}svg")
    y = 0
    for row in BENCHMARK_FLOWSHEETS:
        flowsheets = []
        for name in row:
            root = ElementTree.parse(Path(checkout) / f"{name}{suffix}.svg").getroot()
            for parent in list(root.iter()):
                for child in list(parent):
                    if "aria-label" in child.attrib or not child.tag.startswith(f"{{{svg}}}"):
                        parent.remove(child)
                for key in [key for key in parent.attrib if key.startswith("{")]:
                    del parent.attrib[key]
            flowsheets.append(root)
        aspects = [
            float(root.get("viewBox").split()[2]) / float(root.get("viewBox").split()[3])
            for root in flowsheets
        ]
        height = (width - gap * (len(row) - 1)) / sum(aspects)
        x = 0
        for root, aspect in zip(flowsheets, aspects):
            root.attrib.update(
                x=f"{x:.2f}", y=f"{y:.2f}",
                width=f"{height * aspect:.2f}", height=f"{height:.2f}"
            )
            mosaic.append(root)
            x += height * aspect + gap
        y += height + gap
    mosaic.attrib.update(
        width=f"{width}", height=f"{y - gap:.2f}", viewBox=f"0 0 {width} {y - gap:.2f}"
    )
    ElementTree.ElementTree(mosaic).write("mosaic.svg", encoding="utf-8", xml_declaration=True)
    return {"thumbnails/validation/literature_benchmark": Path("mosaic.svg").resolve()}
