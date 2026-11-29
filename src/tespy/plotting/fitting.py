# -*- coding: utf-8

"""Fitting reports of fluids whose properties are fitted to data.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location tespy/plotting/fitting.py

SPDX-License-Identifier: MIT
"""
import numpy as np

from tespy.plotting.description import Axis
from tespy.plotting.description import PlotDescription
from tespy.plotting.description import Series
from tespy.plotting.description import display_unit
from tespy.plotting.render import draw_matplotlib_grid
from tespy.plotting.render import draw_plotly_grid
from tespy.plotting.style import MARKERS

#: Fitted properties: name in the plots, key of the data and of the units,
#: SI unit, evaluation of the fit at temperatures in K and scale of the axis.
PROPERTIES = (
    ("heat capacity", "heat_capacity", "J/kg/K",
     lambda w, T: w._cp_pT(w._p_ref, T), "linear"),
    ("density", "density", "kg/m3", lambda w, T: w.d_pT(None, T), "linear"),
    ("viscosity", "viscosity", "Pa*s", lambda w, T: w.viscosity_pT(None, T), "log"),
    ("thermal conductivity", "conductivity", "W/m/K",
     lambda w, T: w.conductivity_pT(None, T), "linear"),
)
_TEMPERATURE = ("temperature", "K")
# categorical colors of the fitted curves and of the data points
_FIT_SLOT = 0
_DATA_SLOT = 1


def fitting_report_data(wrapper, units=None, points=100, info=None):
    """Collect the fitting report of a fluid fitted to data: every fitted
    property over temperature with its data and the fit, and the deviation of
    the fit from the data in percent.

    Parameters
    ----------
    wrapper : tespy.tools.fluid_properties.wrappers.FluidPropertyWrapper
        Fluid property wrapper fitted to data, e.g. an
        :py:class:`IncompressibleFluidWrapper`.

    units : dict, optional
        Units to show the values in, by key: :code:`"temperature"`,
        :code:`"heat_capacity"`, :code:`"density"`, :code:`"viscosity"` and
        :code:`"conductivity"`, e.g. :code:`{"temperature": "degC",
        "viscosity": "mPa*s"}`. SI units if not given.

    points : int
        Number of points of the fitted curves.

    info : list, optional
        Further lines of the information block.

    Returns
    -------
    dict
        Plot description by panel: one per property with data and
        :code:`"deviation"`.
    """
    from tespy.tools.units import Units

    data_temperature = getattr(wrapper, "temperature_data", None)
    if data_temperature is None:
        msg = (
            f"{type(wrapper).__name__} of {wrapper.fluid} is not fitted to "
            "data, a fitting report needs a wrapper such as the "
            "IncompressibleFluidWrapper."
        )
        raise TypeError(msg)
    units = dict(units or {})
    known = [_TEMPERATURE[0]] + [key for _, key, *_ in PROPERTIES]
    unknown = [key for key in units if key not in known]
    if unknown:
        msg = f"Unknown units {', '.join(unknown)}, use {', '.join(known)}."
        raise KeyError(msg)

    registry = Units()

    def converter(key, si_unit):
        unit = units.get(key, si_unit)

        def convert(values):
            return registry.convert(np.asarray(values, dtype=float), si_unit, unit)

        return convert, display_unit(registry, unit)

    to_temperature, temperature_unit = converter(*_TEMPERATURE)
    T = np.asarray(data_temperature, dtype=float)
    T_fit = np.linspace(T.min(), T.max(), points)
    x_axis = Axis("temperature", temperature_unit, quantity="T")

    report = {}
    deviations = []
    for slot, (name, key, si_unit, evaluate, scale) in enumerate(PROPERTIES):
        measured = getattr(wrapper, f"{key}_data", None)
        if measured is None:
            continue
        measured = np.asarray(measured, dtype=float)
        to_value, value_unit = converter(key, si_unit)
        deviation = (evaluate(wrapper, T) - measured) / measured * 100
        first = not report
        report[name] = PlotDescription(
            kind="fitting_report",
            x_axis=x_axis,
            y_axis=Axis(name, value_unit, scale=scale, quantity=key),
            series=[
                Series(
                    "data", x=to_temperature(T), y=to_value(measured),
                    kind="markers", slot=_DATA_SLOT, show_legend=first,
                    fields={
                        "T": to_temperature(T), name: to_value(measured),
                        "fit": to_value(evaluate(wrapper, T)),
                        "deviation": deviation,
                    },
                    units={
                        "T": temperature_unit, name: value_unit,
                        "fit": value_unit, "deviation": "%",
                    },
                    reference={"fluid": wrapper.fluid, "property": key},
                ),
                Series(
                    "fit", x=to_temperature(T_fit),
                    y=to_value(evaluate(wrapper, T_fit)), slot=_FIT_SLOT,
                    show_legend=first,
                    reference={"fluid": wrapper.fluid, "property": key},
                ),
            ],
            title=name, info=list(info or []),
        )
        # deviations are points of the data: its color, a marker per property
        deviations.append(Series(
            name, x=to_temperature(T), y=deviation, kind="markers",
            slot=_DATA_SLOT, marker=list(MARKERS)[slot],
            fields={"T": to_temperature(T), "deviation": deviation},
            units={"T": temperature_unit, "deviation": "%"},
            reference={"fluid": wrapper.fluid, "property": key},
        ))

    zero = Series(
        "zero", x=to_temperature([T.min(), T.max()]), y=[0.0, 0.0],
        role="reference", show_legend=False,
    )
    report["deviation"] = PlotDescription(
        kind="fitting_report",
        x_axis=x_axis,
        y_axis=Axis("deviation of the fit", "%", quantity="deviation"),
        series=[zero] + deviations,
        title="deviation", info=list(info or []),
    )
    return report


def plot_fitting_report(wrapper, units=None, axes=None, style=None, logo=None,
                        logo_location=None, info=None, points=100):
    """Plot the fitting report of a fluid fitted to data with matplotlib.

    Parameters
    ----------
    wrapper : tespy.tools.fluid_properties.wrappers.FluidPropertyWrapper
        Fluid property wrapper fitted to data, see
        :py:func:`fitting_report_data`.

    units : dict, optional
        Units to show the values in, see :py:func:`fitting_report_data`.

    axes : list, optional
        Axes to draw into, one per panel. A new figure with three panels per
        row if not given.

    style : str, Style, optional
        Style of the plots, the default style if not given.

    logo : bool, optional
        Show the logo and the information block, in the deviation panel.

    logo_location : str, optional
        Corner of the logo in the deviation panel.

    info : list, optional
        Further lines of the information block.

    points : int
        Number of points of the fitted curves.

    Returns
    -------
    list
        The axes of the panels, the deviation last.
    """
    report = fitting_report_data(wrapper, units, points, info)
    return draw_matplotlib_grid(
        report.values(), axes=axes, columns=3, style=style, logo=logo,
        logo_location=logo_location
    )


def plot_fitting_report_plotly(wrapper, units=None, style=None, logo=None,
                               logo_location=None, info=None, points=100,
                               width=None, height=None):
    """Plot the fitting report of a fluid fitted to data with Plotly.

    Hovering a data point shows the data, the fit and their deviation.

    Parameters
    ----------
    wrapper : tespy.tools.fluid_properties.wrappers.FluidPropertyWrapper
        Fluid property wrapper fitted to data, see
        :py:func:`fitting_report_data`.

    units : dict, optional
        Units to show the values in, see :py:func:`fitting_report_data`.

    style : str, Style, optional
        Style of the plots, the default style if not given.

    logo : bool, optional
        Show the logo and the information block.

    logo_location : str, optional
        Corner of the logo, by default beside the legend.

    info : list, optional
        Further lines of the information block.

    points : int
        Number of points of the fitted curves.

    width, height : int, optional
        Size of the figure in pixels.

    Returns
    -------
    plotly.graph_objects.Figure
    """
    report = fitting_report_data(wrapper, units, points, info)
    return draw_plotly_grid(
        report.values(), columns=3, style=style, logo=logo,
        logo_location=logo_location, width=width or 1100, height=height
    )
