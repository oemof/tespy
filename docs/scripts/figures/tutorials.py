"""Figures written by the tutorial scripts.

The tutorials take the style from the session default
(:code:`tespy.plotting.get_style()`), the update script sets it to the light
or the dark style before running them.
"""
import numpy as np
import pandas as pd

from tespy.plotting import plot_property_diagram

from . import job
from .common import new_figure
from .common import run_tutorial
from .common import thumbnail


@job("gas_turbine")
def gas_turbine(style):
    run_tutorial("basics/gas_turbine.py")
    return {
        f"basics/{name}": f"{name}.svg" for name in (
            "gas_turbine_parametric", "gas_turbine_oxygen",
            "gas_turbine_fuel_composition"
        )
    }


@job("rankine")
def rankine(style):
    run_tutorial("basics/rankine.py")
    return {
        f"basics/{name}": f"{name}.svg" for name in (
            "rankine_ts_diagram", "rankine_parametric", "rankine_partload"
        )
    }


@job("heat_pump")
def heat_pump(style):
    run_tutorial("basics/heat_pump.py")
    return {"basics/heat_pump_parametric": "heat_pump_parametric.svg"}


@job("district_heating")
def district_heating(style):
    run_tutorial("basics/district_heating.py")
    return {"basics/district_heating_partload": "district_heating_partload.svg"}


@job("heat_pump_exergy")
def heat_pump_exergy(style):
    run_tutorial("heat_pump_exergy/all_calculations.py")
    run_tutorial("heat_pump_exergy/plots.py")
    folder = "tutorials/heat_pump_exergy"
    figures = {
        f"{folder}/{name}": f"{name}.svg" for name in (
            "NH3_logph", "NH3_waterfall", "diagram_E_D",
            "diagram_eps_Tamb_Tgeo", "diagram_cop_eps_Tgeo_Ths",
            "diagram_cop_eps_Tgeo_Q"
        )
    }
    figures["thumbnails/model_library/heat_pump_exergy"] = _exergy_destruction_thumbnail(style)
    return figures


def _exergy_destruction_thumbnail(style):
    """Product and destroyed exergy of the components of the NH3 heat pump,
    as in the first panel of the exergy destruction diagram."""
    data = pd.read_csv("NH3_E_D.csv", index_col=0)
    positions = np.arange(len(data.columns))
    fig, ax = new_figure()
    colors = [style.color(0)] + [style.color(1)] * (len(positions) - 2) + [style.color(2)]
    ax.barh(positions, data.loc["E_P"], color=colors)
    ax.barh(positions, data.loc["E_D"], left=data.loc["E_P"], color=style.color(3))
    ax.invert_yaxis()
    ax.yaxis.grid(False)
    return thumbnail(fig)


@job("starting_values")
def starting_values(style):
    names = run_tutorial("advanced/starting_values.py")
    nw = names["generate_network_with_starting_values"]("R290")
    ax = plot_property_diagram(nw, "1", "ph", title="R290 heat pump")

    fig, bars = new_figure()
    names["cop"].plot.bar(ax=bars, legend=False, rot=0)
    bars.xaxis.grid(False)
    return {
        "tutorials/heat_pump_starting_values/COP_by_wf": "COP_by_wf.svg",
        "tutorials/heat_pump_starting_values/logph": ax.figure,
        "thumbnails/how_to_guides/heat_pump_starting_values": thumbnail(fig),
    }


@job("optimization")
def optimization(style):
    names = run_tutorial("advanced/optimization_example.py")
    data, best = names["data"], names["best"]
    fig, ax = new_figure()
    ax.scatter(
        data["extraction pressure 1"], data["extraction pressure 2"],
        c=data["efficiency"], cmap=style.colormap("scale")
    )
    ax.scatter(
        best["extraction pressure 1"], best["extraction pressure 2"],
        color=style.cycle, marker="X", s=240, edgecolors=style.surface,
        linewidths=1.5, zorder=5
    )
    return {
        "tutorials/optimization/optimization_result": "optimization_result.svg",
        "thumbnails/integrate/optimization_result": thumbnail(fig),
    }

