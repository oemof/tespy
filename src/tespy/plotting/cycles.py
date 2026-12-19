# -*- coding: utf-8

"""Property diagrams of the fluid in a part of a network, drawn by CoolPlot.

The diagrams are available for fluids of the CoolProp back end. The state
points are the results of TESPy, CoolPlot draws the isolines, the saturation
dome and the paths between the states.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location tespy/plotting/cycles.py

SPDX-License-Identifier: MIT
"""
import base64
import io
import math
import warnings

from tespy.plotting.branding import LOGO_VARIANTS
from tespy.plotting.branding import LOGO_WIDTH_PT
from tespy.plotting.branding import _box_uri
from tespy.plotting.branding import _info_lines
from tespy.plotting.branding import _logo_artist
from tespy.plotting.branding import _logo_aspect
from tespy.plotting.branding import _logo_data_uri
from tespy.plotting.branding import _logo_image
from tespy.plotting.branding import _plot_area
from tespy.plotting.description import Axis
from tespy.plotting.description import PlotDescription
from tespy.plotting.description import Series
from tespy.plotting.description import _display_unit
from tespy.plotting.settings import _require
from tespy.plotting.settings import _resolve
from tespy.plotting.style import PLOTLY_SIZE
from tespy.plotting.style import PX_PER_PT
from tespy.plotting.style import get_style
from tespy.tools.fluid_properties.helpers import single_fluid
from tespy.tools.fluid_properties.wrappers.coolprop import CoolPropWrapper

#: Diagram types, vertical axis first, and their (x, y) quantities.
DIAGRAM_TYPES = {
    "ph": ("h", "p"),
    "Ts": ("s", "T"),
    "hs": ("s", "h"),
    "ps": ("s", "p"),
    "prho": ("rho", "p"),
    "Trho": ("rho", "T"),
    "pT": ("T", "p"),
}

# label and network quantity of the state values
_QUANTITIES = {
    "T": ("temperature", "temperature"),
    "p": ("pressure", "pressure"),
    "h": ("specific enthalpy", "enthalpy"),
    "s": ("specific entropy", "entropy"),
    "v": ("specific volume", "specific_volume"),
    "m": ("mass flow", "mass_flow"),
}
_DENSITY_UNIT = "kg/m3"
_BASIS = {"mass": "mass", "molar": "mole"}
_CYCLE = "process"
#: Size of new matplotlib figures of property diagrams in inches.
MATPLOTLIB_SIZE = (8, 6)
#: Height of Plotly figures of property diagrams in pixels.
PLOTLY_HEIGHT = 480


def _branch(nw, connection_label):
    if connection_label not in nw.conns.index:
        msg = f"There is no connection with the label {connection_label}."
        raise KeyError(msg)
    connection = nw.get_conn(connection_label)
    for branch in nw.fluid_wrapper_branches.values():
        if connection in branch["connections"]:
            return branch["connections"], branch["components"]


def _fluid(connection):
    fluid = single_fluid(connection.fluid_data)
    if fluid is None:
        msg = (
            f"The fluid of connection {connection.label} is a mixture of "
            f"{', '.join(connection.fluid.val)}. Property diagrams are "
            "available for single CoolProp fluids only."
        )
        raise ValueError(msg)
    wrapper = connection.fluid.wrapper[fluid]
    if not isinstance(wrapper, CoolPropWrapper):
        msg = (
            f"The fluid {fluid} of connection {connection.label} uses "
            f"{type(wrapper).__name__}. Property diagrams are available for "
            "fluids of the CoolProp back end only."
        )
        raise ValueError(msg)
    components = wrapper.fluid.split("&")
    basis = None
    if wrapper.mixture_type is not None:
        if wrapper.mixture_type not in _BASIS:
            msg = (
                f"The fluid {fluid} has a {wrapper.mixture_type} based "
                "composition. Property diagrams need a mass or molar based "
                "composition."
            )
            raise ValueError(msg)
        basis = _BASIS[wrapper.mixture_type]
        components = [
            f"{name}[{fraction}]"
            for name, fraction in zip(components, wrapper.fractions)
        ]
    return f"{wrapper.back_end}::{'&'.join(components)}", basis


def _paths(connections, components):
    """Pairs of connection labels a component connects by a process."""
    paths = []
    # a cycle closer is listed at both ends of its branch
    for component in dict.fromkeys(components):
        pairs = []
        if component.num_i == component.num_o:
            pairs = list(zip(component.inl, component.outl))
        elif component.num_i == 1:
            pairs = [(component.inl[0], o) for o in component.outl]
        elif component.num_o == 1:
            pairs = [(i, component.outl[0]) for i in component.inl]
        paths += [
            [a.label, b.label] for a, b in pairs
            if a in connections and b in connections
        ]
    return paths


def _state_value(connection, quantity):
    if quantity == "rho":
        return 1 / connection.vol.val_SI
    return connection.get_attr(quantity).val


#: Margins of the calculation region around the states, the defaults of
#: CoolPlot's TpLimits.around.
T_MARGIN_K = 40.0
P_FACTOR = 2.0
#: Grid the temperature bounds of the region are widened to. Pressures are
#: widened to 1, 2 or 5 times a power of ten.
T_GRID_K = 50.0
#: Most lines per family of isolines.
MAX_LINES = 8

_cache = {}


def clear_diagram_cache():
    """Drop the isolines kept from earlier property diagrams.

    The isolines of a property diagram are kept for the session and reused
    by later diagrams of the same fluid and region.
    """
    _cache.clear()


def _curve_cache():
    from coolplot.engine import CurveCache

    if "curves" not in _cache:
        _cache["curves"] = CurveCache()
    return _cache["curves"]


def _tp_limits(connections):
    """Temperature and pressure region around the states in SI units.

    The margins are widened to a coarse grid: similar cycles, e.g. the
    points of a parameter sweep, then share the region and with it the
    isolines kept from earlier diagrams.
    """
    T = [c.T.val_SI for c in connections]
    p = [c.p.val_SI for c in connections]
    p_low, p_high = min(p) / P_FACTOR, max(p) * P_FACTOR
    decade_low = 10.0 ** math.floor(math.log10(p_low))
    decade_high = 10.0 ** math.floor(math.log10(p_high))
    return [
        max(math.floor((min(T) - T_MARGIN_K) / T_GRID_K) * T_GRID_K, 0.0),
        math.ceil((max(T) + T_MARGIN_K) / T_GRID_K) * T_GRID_K,
        max(m * decade_low for m in (1, 2, 5) if m * decade_low <= p_low),
        min(m * decade_high for m in (1, 2, 5, 10) if m * decade_high >= p_high),
    ]


def _axis_range(values, scale, padding=0.3):
    low, high = min(values), max(values)
    # states at one value carry round-off from the solver, a span that small
    # would give a view of zero height
    flat = math.isclose(low, high, rel_tol=1e-9)
    if scale == "log":
        low, high = math.log10(low), math.log10(high)
    delta = (abs(high) * 0.1 or 1.0) if flat else high - low
    low, high = low - padding * delta, high + padding * delta
    if scale == "log":
        return [10 ** low, 10 ** high]
    return [low, high]


def property_diagram_data(nw, connection_label, diagram_type="ph", title=None,
                          info=None, tp_limits=None):
    """Collect the data of a property diagram of a part of a network.

    The part is the fluid branch of the connection: all connections with the
    same fluid that are linked by components.

    Parameters
    ----------
    nw : tespy.networks.network.Network
        Solved network.

    connection_label : str
        Label of any connection of the branch.

    diagram_type : str
        Type of diagram, vertical axis first, see :py:data:`DIAGRAM_TYPES`.

    title : str, optional
        Title of the plot.

    info : list, optional
        Further lines of the information block.

    tp_limits : list, optional
        Region the isolines are computed in as :code:`[T_min, T_max, p_min,
        p_max]` in K and Pa. By default the region follows the states with
        a margin. A fixed region keeps the isolines identical between
        diagrams, e.g. for all points of a parameter sweep.

    Returns
    -------
    tespy.plotting.description.PlotDescription
    """
    if diagram_type not in DIAGRAM_TYPES:
        msg = (
            f"The diagram type {diagram_type} is unknown, use one of "
            f"{', '.join(DIAGRAM_TYPES)}."
        )
        raise ValueError(msg)
    connections, components = _branch(nw, connection_label)
    connections = sorted(connections, key=lambda c: list(nw.conns.index).index(c.label))
    fluid, basis = _fluid(nw.get_conn(connection_label))
    units = nw.units.default

    # the specific volume of a connection is vol, v is its volumetric flow
    fields = {
        key: [c.get_attr("vol" if key == "v" else key).val for c in connections]
        for key in _QUANTITIES
    }
    field_units = {
        key: _display_unit(nw.units, units[quantity])
        for key, (_, quantity) in _QUANTITIES.items()
    }
    axes = []
    for quantity in DIAGRAM_TYPES[diagram_type]:
        scale = "log" if quantity == "p" else "linear"
        values = [_state_value(c, quantity) for c in connections]
        if quantity == "rho":
            label, unit = "density", _DENSITY_UNIT
        else:
            label, unit = _QUANTITIES[quantity][0], field_units[quantity]
        axes.append((Axis(
            label, unit, scale=scale, range=_axis_range(values, scale),
            quantity=quantity
        ), values))
    (x_axis, x), (y_axis, y) = axes

    states = Series(
        fluid, x=x, y=y, kind="markers", role="cycle", fields=fields,
        units=field_units,
        references=[{"connection": c.label} for c in connections],
    )
    return PlotDescription(
        kind="property_diagram", x_axis=x_axis, y_axis=y_axis,
        series=[states], title=title or "", info=list(info or []),
        extra={
            "fluid": fluid, "basis": basis, "diagram_type": diagram_type,
            "tp_limits": (
                _tp_limits(connections) if tp_limits is None
                else [float(v) for v in tp_limits]
            ),
            "paths": _paths(connections, components),
            "states_SI": {
                c.label: {"p": c.p.val_SI, "h": c.h.val_SI} for c in connections
            },
            "units": {
                quantity: units[quantity]
                for quantity in [q for _, q in _QUANTITIES.values()]
                + ["temperature_difference"]
            },
        },
    )


def _unit_system(units):
    """CoolPlot unit system of the network units."""
    from coolplot.core.units import Unit
    from coolplot.core.units import get_unit_system

    from tespy.tools.units import Units

    converter = Units()
    system = get_unit_system("SI")
    for key, quantity in (("T", "temperature"), ("p", "pressure"),
                          ("h", "enthalpy"), ("s", "entropy"),
                          ("u", "enthalpy"), ("v", "specific_volume")):
        unit = units[quantity]
        si = converter.default[quantity]
        offset = converter.convert(0, si, unit)
        scale = converter.convert(1, si, unit) - offset
        difference = units["temperature_difference"] if key == "T" else unit
        system = system.with_unit(key, Unit(
            _display_unit(converter, unit), scale, offset,
            _display_unit(converter, difference)
        ))
    return system


def _theme(style):
    """CoolPlot theme of a style."""
    from dataclasses import replace

    from coolplot.style.theme import get_theme
    from coolplot.style.values import Font
    from coolplot.style.values import LineStyle
    from coolplot.style.values import MarkerStyle
    from coolplot.style.values import TextStyle

    def font(size, **kwargs):
        return Font(family=tuple(style.font_family), size_pt=size, **kwargs)

    base = get_theme("dark" if style.dark else "default")
    dashes = {"solid": "solid", "dash": "dashed", "dashdot": "dashdot", "dot": "dotted"}
    if style.isolines is None:
        categorical, slot_dashes = (style.muted,), tuple(dashes[d] for d in style.dashes)
        isolines = None
    else:
        categorical, slot_dashes = style.categorical[:4], ("solid",)
        isolines = dict(style.isolines)
        isolines.setdefault("v", isolines.get("rho", style.muted))
    surface = style.surface
    return base.with_(
        name=style.name,
        categorical=categorical,
        isoline_colors=isolines,
        slot_dashes=slot_dashes,
        saturation=LineStyle(color=style.ink, width_pt=1.5, casing_color=surface, casing_width_pt=1.0),
        quality=LineStyle(color=style.muted, width_pt=0.5),
        isoline_label=TextStyle(
            font=font(7.5), color=style.ink_secondary, halo_color=surface,
            halo_width_pt=2.0
        ),
        processes=(LineStyle(
            color=style.cycle, width_pt=2.0, casing_color=surface,
            casing_width_pt=1.5
        ),),
        state_points=(MarkerStyle(
            shape="o", size_pt=6.0, face_color=style.cycle, edge_color=surface,
            edge_width_pt=1.0
        ),),
        state_number=TextStyle(
            font=font(8.0, weight="bold"), color=style.ink, halo_color=surface,
            halo_width_pt=2.0
        ),
        axes=replace(
            base.axes, background=surface, figure_background=surface,
            frame_color=style.frame, tick_color=style.frame,
            tick_label=TextStyle(font=font(8.0), color=style.ink_secondary),
            axis_label=TextStyle(font=font(9.5), color=style.ink),
            title=TextStyle(font=font(11.0, weight="bold"), color=style.ink),
            grid_major=LineStyle(color=style.grid, width_pt=0.5),
            legend=replace(base.axes.legend, visible=False),
        ),
    )


def _diagram(description, style, branding, diagram_hook):
    """CoolPlot diagram of a property diagram description."""
    from coolplot import PropertyDiagram
    from coolplot.spec.fluid import FluidSpec

    extra = description.extra
    fluid = FluidSpec.parse(extra["fluid"], basis=extra["basis"])
    diagram = PropertyDiagram(
        fluid, extra["diagram_type"], units=_unit_system(extra["units"]),
        tp_limits=extra["tp_limits"], theme=_theme(style),
        cache=_curve_cache()
    )
    diagram.settings = diagram.settings.with_(branding=branding)
    diagram.set_default_lines(num=MAX_LINES, labels=True, rounding=True)
    _limit_lines(diagram)
    diagram.set_view(
        x_limits=description.x_axis.range, y_limits=description.y_axis.range
    )
    labels = [r["connection"] for r in description.series[0].references]
    numbers = {label: i + 1 for i, label in enumerate(labels)}
    diagram.add_cycle(
        _CYCLE,
        {numbers[label]: extra["states_SI"][label] for label in labels},
        loops=[[numbers[a], numbers[b]] for a, b in extra["paths"]],
        units="SI", numbers=False, labels={n: label for label, n in numbers.items()},
    )
    if description.title:
        diagram.title = description.title
    if diagram_hook is not None:
        diagram_hook(diagram)
    return diagram


def _limit_lines(diagram):
    """Fewer lines in families whose round values exceed :py:data:`MAX_LINES`.

    CoolPlot takes the round step closest to the span over the number of
    lines, which can give a few lines more than asked for.
    """
    from coolplot.engine.planning import isoline_values_SI

    domain = diagram.engine.domain(diagram.spec)
    for key, line_set in diagram.line_sets().items():
        num = line_set.num
        while num > 2 and len(isoline_values_SI(diagram.spec, line_set, domain)) > MAX_LINES:
            num -= 1
            diagram.set_lines(key, num=num, labels=line_set.labels, rounding=True)
            line_set = diagram.line_sets()[key]


def _png_data_uri(image):
    from matplotlib import pyplot as plt

    buffer = io.BytesIO()
    plt.imsave(buffer, image, format="png")
    return "data:image/png;base64," + base64.b64encode(buffer.getvalue()).decode()


def _branding(style, logo, location, lines, pictures=()):
    from coolplot.spec.settings import BrandingSettings

    if not logo:
        return BrandingSettings(references="none", versions=False)
    if location == "right":
        msg = (
            "Property diagrams place the logo inside the plot, use a corner "
            "or 'auto' as logo_location."
        )
        raise ValueError(msg)
    return BrandingSettings(
        logo=pictures, logo_width_pt=LOGO_WIDTH_PT,
        references="short", versions=True, lines=tuple(lines),
        location=location,
    )


def _draw_property_diagram_matplotlib(description, ax=None, style=None, logo=None,
                                     logo_location=None, diagram_hook=None):
    """Draw a property diagram description with matplotlib, see
    :py:func:`tespy.plotting.render.draw_matplotlib`.

    Parameters
    ----------
    diagram_hook : callable, optional
        Called with the :code:`coolplot.PropertyDiagram` before it is drawn,
        e.g. to change isolines or limits.
    """
    from matplotlib import pyplot as plt

    style = get_style(style)
    logo, location = _resolve(logo, logo_location)
    if ax is None:
        with plt.rc_context(style.rc_params()):
            _, ax = plt.subplots(figsize=MATPLOTLIB_SIZE, layout="constrained")
    _draw_diagram_matplotlib(description, ax, style, logo, location, diagram_hook)
    return ax


def _draw_diagram_matplotlib(description, ax, style, logo, location, diagram_hook,
                             layout_only=False):
    """Draw a property diagram description into matplotlib axes and return
    the CoolPlot diagram.

    CoolPlot draws the logo as PNG image. A TESPy logo is drawn as vector
    paths afterwards, CoolPlot gets a blank image of its shape for the
    layout, and so it does if only the layout is of interest.
    """
    import numpy as np
    from coolplot.render.mpl import MatplotlibRenderer
    from matplotlib import pyplot as plt

    vector = style.logo in LOGO_VARIANTS
    pictures = ()
    if logo and (vector or layout_only):
        pictures = (_png_data_uri(np.zeros((100, round(100 * _logo_aspect(style.logo)), 4))),)
    elif logo:
        pictures = (_png_data_uri(_logo_image(style.logo)),)
    branding = _branding(style, logo, location, _info_lines(description.info), pictures)
    # CoolPlot keeps the isoline labels clear of its own, centered title
    params = {**style.rc_params(), "axes.titlelocation": "center"}
    with plt.rc_context(params), warnings.catch_warnings():
        # CoolPlot reports isolines outside the view, which is expected
        warnings.filterwarnings("ignore", "Skipping the line", UserWarning)
        diagram = _diagram(description, style, branding, diagram_hook)
        diagram.draw(MatplotlibRenderer(ax=ax))
    if logo and vector and not layout_only:
        _vector_logo_into_badge(ax, style)
    return diagram


def _vector_logo_into_badge(ax, style):
    """Put the vector logo in place of the image in CoolPlot's badge, which
    a browser would show pixelated in SVG output."""
    from matplotlib.offsetbox import AnchoredOffsetbox
    from matplotlib.offsetbox import OffsetImage

    for box in ax.findobj(AnchoredOffsetbox):
        children = box.get_child().get_children()
        for index, child in enumerate(children):
            if isinstance(child, OffsetImage):
                logo = _logo_artist(style.logo)
                logo.set_figure(box.figure)
                logo.axes = ax
                children[index] = logo


def _matplotlib_corner(description, style, diagram_hook):
    """Corner CoolPlot gives the badge of the matplotlib version of a
    diagram.

    CoolPlot chooses the corner for the size of the plot area in points,
    which differs between the back ends, so the Plotly version takes the
    corner of a matplotlib layout.
    """
    from matplotlib import pyplot as plt
    from matplotlib.figure import Figure

    with plt.rc_context(style.rc_params()):
        ax = Figure(figsize=MATPLOTLIB_SIZE, layout="constrained").add_subplot()
    diagram = _draw_diagram_matplotlib(description, ax, style, True, "auto", diagram_hook, True)
    return diagram.scene.axes.badge.location


def _draw_property_diagram_plotly(description, style=None, logo=None, logo_location=None,
                                 width=None, height=None, diagram_hook=None):
    """Draw a property diagram description with Plotly, see
    :py:func:`tespy.plotting.render.draw_plotly`.

    The badge takes the corner of the matplotlib version.

    Parameters
    ----------
    diagram_hook : callable, optional
        Called with the :code:`coolplot.PropertyDiagram` before it is drawn,
        once more for the matplotlib version if the corner of the logo is
        chosen automatically.
    """
    _require("plotly.graph_objects", "plotly")
    from coolplot.render.plotly import PlotlyRenderer

    from tespy.plotting.render import _customdata
    from tespy.plotting.render import _hovertemplate

    style = get_style(style)
    logo, location = _resolve(logo, logo_location)
    if logo and location == "auto":
        location = _matplotlib_corner(description, style, diagram_hook)
    # CoolPlot draws the text of the badge in Plotly, TESPy adds the logo
    branding = _branding(style, logo, location, _info_lines(description.info))
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "Skipping the line", UserWarning)
        diagram = _diagram(description, style, branding, diagram_hook)
        size = {"width": width or PLOTLY_SIZE[0], "height": height or PLOTLY_HEIGHT}
        figure = diagram.draw(PlotlyRenderer(**size)).figure

    states = description.series[0]
    for trace in figure.data:
        if (trace.meta or {}).get("item") == f"cycle/{_CYCLE}/states":
            trace.customdata = _customdata(states)
            trace.hovertemplate = _hovertemplate(states, description)
            trace.meta = {**trace.meta, "role": "cycle"}
        else:
            trace.hoverinfo = "skip"
    figure.update_layout(
        meta={"tespy": description.to_dict()},
        hoverlabel={
            "bgcolor": style.surface, "bordercolor": style.frame,
            "font": {"color": style.ink}
        },
    )
    if logo and figure.layout.shapes:
        _logo_into_badge(figure, style)
    return figure


def _logo_into_badge(figure, style):
    """Grow the badge box CoolPlot drew in a Plotly figure by the height of
    the logo and put the logo above its lines."""
    box = figure.layout.shapes[0]
    plot_width, plot_height = _plot_area(figure)
    pad_x, pad_y = 6 / plot_width, 5 / plot_height
    logo_px = LOGO_WIDTH_PT * PX_PER_PT
    size_x = logo_px / plot_width
    size_y = logo_px / _logo_aspect(style.logo) / plot_height
    grow = size_y + pad_y
    lines = [
        a for a in figure.layout.annotations
        if a.xref == "paper" and a.yref == "paper"
        and box.x0 <= a.x <= box.x1 and box.y0 <= a.y <= box.y1
    ]
    if (box.y0 + box.y1) / 2 > 0.5:
        # a badge at the top keeps its upper edge, the lines move down
        box.y0 -= grow
        for line in lines:
            line.y -= grow
    else:
        box.y1 += grow
    # Plotly draws shapes above images, the fill of the box would lie on the
    # logo: the box keeps its frame only, its fill becomes an image below
    # the logo
    fill, opacity = box.fillcolor or style.surface, box.opacity
    box.fillcolor = "rgba(0,0,0,0)"
    figure.add_layout_image(
        source=_box_uri(1, 1, fill), xref="paper", yref="paper",
        x=box.x0, y=box.y1,
        sizex=box.x1 - box.x0, sizey=box.y1 - box.y0, sizing="stretch",
        xanchor="left", yanchor="top", layer="above",
        opacity=1 if opacity is None else opacity
    )
    figure.add_layout_image(
        source=_logo_data_uri(style.logo), xref="paper", yref="paper",
        x=box.x0 + pad_x, y=box.y1 - pad_y, sizex=size_x, sizey=size_y,
        sizing="contain", xanchor="left", yanchor="top", layer="above"
    )


def plot_property_diagram(nw, connection_label, diagram_type="ph", ax=None,
                          style=None, logo=None, logo_location=None,
                          title=None, info=None, diagram_hook=None,
                          tp_limits=None):
    """Plot a property diagram of a part of a network with matplotlib.

    Parameters
    ----------
    nw : tespy.networks.network.Network
        Solved network.

    connection_label : str
        Label of any connection of the fluid branch to plot.

    diagram_type : str
        Type of diagram, vertical axis first, see :py:data:`DIAGRAM_TYPES`.

    ax : matplotlib.axes.Axes, optional
        Axes to draw into, a new figure if not given.

    style : str, Style, optional
        Style of the plot.

    logo : bool, optional
        Show the logo and the information block.

    logo_location : str, optional
        Corner of the logo and the information block.

    title : str, optional
        Title of the plot.

    info : list, optional
        Further lines of the information block.

    diagram_hook : callable, optional
        Called with the :code:`coolplot.PropertyDiagram` before it is drawn,
        e.g. to change isolines or limits.

    tp_limits : list, optional
        Region the isolines are computed in, see
        :py:func:`property_diagram_data`.

    Returns
    -------
    matplotlib.axes.Axes
    """
    description = property_diagram_data(
        nw, connection_label, diagram_type, title, info, tp_limits
    )
    return _draw_property_diagram_matplotlib(
        description, ax=ax, style=style, logo=logo,
        logo_location=logo_location, diagram_hook=diagram_hook
    )


def plot_property_diagram_plotly(nw, connection_label, diagram_type="ph",
                                 style=None, logo=None, logo_location=None,
                                 title=None, info=None, width=None,
                                 height=None, diagram_hook=None,
                                 tp_limits=None):
    """Plot a property diagram of a part of a network with Plotly.

    Hovering a state shows its values and the label of its connection. The
    logo takes the corner it has in the matplotlib version, the figure is 640
    x 480 pixels by default. See :py:func:`plot_property_diagram` for the
    parameters.

    Returns
    -------
    plotly.graph_objects.Figure
    """
    description = property_diagram_data(
        nw, connection_label, diagram_type, title, info, tp_limits
    )
    return _draw_property_diagram_plotly(
        description, style=style, logo=logo, logo_location=logo_location,
        width=width, height=height, diagram_hook=diagram_hook
    )
