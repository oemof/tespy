# -*- coding: utf-8

"""Draw plot descriptions with matplotlib or Plotly.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location tespy/plotting/render.py

SPDX-License-Identifier: MIT
"""
import base64

from tespy.plotting.branding import LEGEND_FONT
from tespy.plotting.branding import LOGO_WIDTH_PT
from tespy.plotting.branding import _info_lines
from tespy.plotting.branding import _logo_aspect
from tespy.plotting.branding import _logo_data_uri
from tespy.plotting.branding import add_logo
from tespy.plotting.settings import CORNERS
from tespy.plotting.settings import _require
from tespy.plotting.settings import _resolve
from tespy.plotting.style import DASHES
from tespy.plotting.style import MARKERS
from tespy.plotting.style import PLOTLY_MARGIN
from tespy.plotting.style import PLOTLY_SIZE
from tespy.plotting.style import PX_PER_PT
from tespy.plotting.style import get_style

#: Gap around and corner radius of the cells of a matrix plot as fractions
#: of the cell size.
CELL_GAP = 0.075
CELL_RADIUS = 0.17
#: Corner radius of the outline of a box annotation in axis units.
BOX_RADIUS = 0.25
#: Tick labels of matrix plots are left out beyond this number.
MAX_TICK_LABELS = 60
#: Font size of the tick labels of matrix plots in Plotly in pixels.
TICK_FONT_PX = 9
#: Space between the columns of panels in pixels, without and with
#: secondary axes.
GRID_GAP_PX = {False: 90, True: 180}
#: A label of an annotation weighs as this share of the data in its corner.
LABEL_LOAD = 0.1


def _series_color(series, style):
    """Color of a series from its role."""
    if series.role == "category":
        return style.color(series.slot)
    if series.role == "reference":
        return style.muted
    if series.role == "scale":
        from matplotlib.colors import to_hex
        return to_hex(style.colormap("scale")(series.color_value))
    return getattr(style, series.role)


def _cell_colors(style):
    """Colors of the cells of a matrix plot by their kind.

    Returns
    -------
    list
        Colors of an empty cell, a recessive entry, an entry and a
        highlighted entry: the grid color, the first categorical color
        faded into the surface and the first two categorical colors of the
        style.
    """
    from matplotlib.colors import to_hex
    from matplotlib.colors import to_rgb

    entry, surface = to_rgb(style.color(0)), to_rgb(style.surface)
    recessive = to_hex([0.4 * e + 0.6 * s for e, s in zip(entry, surface)])
    return [style.grid, recessive, style.color(0), style.color(1)]


def _annotation_color(annotation, style):
    if annotation.role == "invalid":
        return style.invalid
    return style.ink_secondary


def _corner_loads(description):
    """Share of the data of a plot near each corner.

    Returns
    -------
    dict
        Corner name and the share of the points of all lines and markers
        that lie in the corner region, lines are sampled between their
        points.
    """
    import math

    points = []
    secondary = []
    for series in description.series:
        x, y = list(series.x), list(series.y)
        if series.secondary:
            # against its own axis, see below
            secondary += list(zip(x, y))
            continue
        if series.kind in ("heatmap", "contour"):
            return {corner: 1.0 for corner in CORNERS}
        if series.kind == "cells":
            # the empty triangle of a matrix is free
            points += [
                (x[j], y[i]) for i, row in enumerate(series.z)
                for j, value in enumerate(row) if value
            ]
            continue
        steps = 8 if "line" in series.kind else 1
        for i in range(len(x)):
            points.append((x[i], y[i]))
            if i and steps > 1:
                points += [
                    (x[i - 1] + (x[i] - x[i - 1]) * k / steps,
                     y[i - 1] + (y[i] - y[i - 1]) * k / steps)
                    for k in range(1, steps)
                ]
    groups = [(points, description.y_axis)]
    if secondary and description.y2_axis is not None:
        groups.append((secondary, description.y2_axis))
    loads = dict.fromkeys(CORNERS, 0.0)
    total = sum(len(group) for group, _ in groups)
    for group, y_axis in groups:
        for fx, fy in zip(*_fractions(group, description.x_axis, y_axis)):
            if math.isnan(fx) or math.isnan(fy):
                continue
            vertical = "upper" if fy > 0.7 else "lower" if fy < 0.3 else None
            horizontal = "right" if fx > 0.6 else "left" if fx < 0.4 else None
            if vertical and horizontal:
                loads[f"{vertical} {horizontal}"] += 1 / max(total, 1)
    return loads


def _fractions(points, x_axis, y_axis):
    """Positions of points as fractions of the ranges of their axes."""
    import math

    fractions = []
    for index, axis in ((0, x_axis), (1, y_axis)):
        values = [p[index] for p in points]
        if axis.scale == "log":
            values = [math.log10(v) if v and v > 0 else float("nan") for v in values]
        finite = [v for v in values if v is not None and math.isfinite(v)]
        low, high = (min(finite), max(finite)) if finite else (0.0, 1.0)
        if axis.range is not None:
            low, high = axis.range
            if axis.scale == "log":
                low, high = math.log10(low), math.log10(high)
        span = (high - low) or 1.0
        fractions.append([
            (v - low) / span if v is not None and math.isfinite(v) else float("nan")
            for v in values
        ])
    return fractions


def _choose_corner(description, location):
    """Corner of the block of legend, logo and information.

    The automatic location is the corner with the least data, the lower
    right one if several are empty. A matrix has no free corner, the block
    is placed next to it.
    """
    if location != "auto":
        return location
    if any(series.kind == "cells" for series in description.series):
        return "right"
    loads = _corner_loads(description)
    for corner in _label_corners(description):
        loads[corner] += LABEL_LOAD
    return min(reversed(CORNERS), key=loads.get)


def _label_corners(description):
    """Corners the labels of the annotations lie in."""
    labels = [
        a for a in description.annotations
        if a.text and a.kind in ("segment", "vline", "text")
    ]
    if not labels:
        return []
    points = [
        ((a.x[0] + a.x[1]) / 2, (a.y[0] + a.y[1]) / 2) if a.kind == "segment"
        else (a.x[0], None if a.kind == "vline" else a.y[0])
        for a in labels
    ]
    # without a range of its own, an axis spans the data
    data = [
        (x, y) for series in description.series
        if not series.secondary and series.kind not in ("heatmap", "contour", "cells")
        for x, y in zip(series.x, series.y)
    ]
    fx, fy = _fractions(points + data, description.x_axis, description.y_axis)
    corners = []
    for label, f, g in zip(labels, fx, fy):
        # the label of a vertical line is at the top of the plot
        g = 1.0 if label.kind == "vline" else g
        vertical = "upper" if g > 0.7 else "lower" if g < 0.3 else None
        horizontal = "right" if f > 0.6 else "left" if f < 0.4 else None
        if vertical and horizontal:
            corners.append(f"{vertical} {horizontal}")
    return corners


def _legend_labels(description):
    """Legend label per series, one entry per group."""
    seen = set()
    labels = []
    for series in description.series:
        key = series.group or series.name
        if not series.show_legend or not series.name or key in seen:
            labels.append(None)
            continue
        seen.add(key)
        labels.append(key)
    return labels


def draw_matplotlib(description, ax=None, style=None, logo=None, logo_location=None, **kwargs):
    """Draw a plot description with matplotlib.

    Parameters
    ----------
    description : tespy.plotting.description.PlotDescription
        The plot.

    ax : matplotlib.axes.Axes, optional
        Axes to draw into, a new figure if not given.

    style : str, Style, optional
        Style of the plot, the default style if not given.

    logo : bool, optional
        Show the logo and the information block.

    logo_location : str, optional
        Location of the logo, see
        :py:data:`tespy.plotting.settings.LOGO_LOCATIONS`.

    kwargs
        Passed on to the drawing of special plot kinds, e.g.
        :code:`diagram_hook` for property diagrams.

    Returns
    -------
    matplotlib.axes.Axes
    """
    if description.kind == "property_diagram":
        from tespy.plotting.cycles import _draw_property_diagram_matplotlib
        return _draw_property_diagram_matplotlib(
            description, ax=ax, style=style, logo=logo,
            logo_location=logo_location, **kwargs
        )

    from matplotlib import pyplot as plt

    style = get_style(style)
    logo, location = _resolve(logo, logo_location)
    with plt.rc_context(style.rc_params()):
        if ax is None:
            _, ax = plt.subplots(figsize=(7.5, 5), layout="constrained")
        style_matplotlib_axes(ax, style)
        labels = _legend_labels(description)
        ax2 = None
        if description.y2_axis is not None:
            ax2 = ax.twinx()
            _style_secondary_axes(ax2, description.y2_axis, style)
        for series, label in zip(description.series, labels):
            target = ax2 if series.secondary and ax2 is not None else ax
            _draw_series_matplotlib(target, series, label, style, description)
        _set_axes_matplotlib(ax, description, style.font_size)
        for annotation in description.annotations:
            _draw_annotation_matplotlib(ax, annotation, style)
        if description.title:
            ax.set_title(description.title)
        entries = []
        if sum(label is not None for label in labels) > 1:
            entries = [
                (label, _legend_handle(series, style))
                for series, label in zip(description.series, labels)
                if label is not None
            ]
        if logo or entries:
            add_logo(
                ax, style, _choose_corner(description, location),
                description.info, logo=logo, entries=entries,
                background=any(s.z is not None for s in description.series)
            )
    return ax


def _style_secondary_axes(ax2, axis, style):
    """A twin axes for series against the secondary y-axis: its frame on
    the right, no grid of its own."""
    ax2.set_ylabel(axis.title, color=style.ink)
    ax2.set_yscale(axis.scale)
    if axis.range is not None:
        ax2.set_ylim(*axis.range)
    ax2.grid(False)
    ax2.tick_params(colors=style.frame, labelcolor=style.ink_secondary)
    for name, spine in ax2.spines.items():
        spine.set_color(style.frame)
        spine.set_visible(name == "right")


def style_matplotlib_axes(ax, style):
    """Apply the style to axes that were created outside the style."""
    ax.set_facecolor(style.surface)
    ax.figure.set_facecolor(style.surface)
    for name, spine in ax.spines.items():
        spine.set_color(style.frame)
        spine.set_visible(name in ("left", "bottom") or style.frame == style.ink)
    ax.tick_params(colors=style.frame, labelcolor=style.ink_secondary)
    ax.xaxis.label.set_color(style.ink)
    ax.yaxis.label.set_color(style.ink)
    ax.title.set_color(style.ink)
    ax.grid(True, color=style.grid, linewidth=0.5)
    ax.set_axisbelow(True)


def _draw_series_matplotlib(ax, series, label, style, description):
    label = label or "_nolegend_"
    if series.kind == "cells":
        from matplotlib.patches import FancyBboxPatch

        gap, radius = CELL_GAP, CELL_RADIUS
        colors = _cell_colors(style)
        for i, row in enumerate(series.z):
            for j, kind in enumerate(row):
                ax.add_patch(FancyBboxPatch(
                    (series.x[j] - 0.5 + gap, series.y[i] - 0.5 + gap),
                    1 - 2 * gap, 1 - 2 * gap, linewidth=0,
                    boxstyle=f"round,pad=0,rounding_size={radius}",
                    facecolor=colors[kind]
                ))
        ax.set_aspect("equal")
        ax.grid(False)
        ax.tick_params(length=0)
        for spine in ax.spines.values():
            spine.set_visible(False)
        return
    if series.kind in ("heatmap", "contour"):
        cmap = style.colormap()
        if series.kind == "heatmap":
            mappable = ax.pcolormesh(
                series.x, series.y, series.z, cmap=cmap, shading="nearest",
                edgecolors=style.surface, linewidth=1.0
            )
        else:
            mappable = ax.contourf(series.x, series.y, series.z, levels=12, cmap=cmap)
            lines = ax.contour(
                series.x, series.y, series.z, levels=mappable.levels,
                colors=style.surface, linewidths=0.5
            )
            ax.clabel(lines, fontsize=style.font_size * 0.7, colors=style.ink)
        ax.grid(False)
        colorbar = ax.figure.colorbar(mappable, ax=ax, pad=0.02)
        colorbar.outline.set_visible(False)
        if description.z_axis is not None:
            colorbar.set_label(description.z_axis.title)
        return
    ax.plot(series.x, series.y, zorder=3, label=label, **_legend_handle(series, style))


def _legend_handle(series, style):
    """matplotlib keywords of the mark of a series, also used for its
    legend handle."""
    if series.kind in ("heatmap", "contour"):
        return {"facecolor": style.colormap()(0.6), "linewidth": 0}
    color = _series_color(series, style)
    kwargs = {"color": color, "linestyle": DASHES[series.dash or style.dash(series.slot)]}
    if series.kind in ("markers", "line+markers"):
        kwargs.update({
            "marker": MARKERS[series.marker or style.marker(series.slot)],
            "markeredgecolor": style.surface, "markeredgewidth": 0.8
        })
    if series.kind == "markers":
        kwargs["linestyle"] = "none"
    return kwargs


def _set_axes_matplotlib(ax, description, style_font_size):
    for axis, set_label, set_scale, set_limits in (
            (description.x_axis, ax.set_xlabel, ax.set_xscale, ax.set_xlim),
            (description.y_axis, ax.set_ylabel, ax.set_yscale, ax.set_ylim)):
        set_label(axis.title)
        set_scale(axis.scale)
        if axis.range is not None:
            set_limits(*axis.range)
    small = style_font_size * 0.8
    for axis, set_ticks, rotation in (
            (description.x_axis, ax.set_xticks, 90),
            (description.y_axis, ax.set_yticks, 0)):
        if axis.tick_labels and len(axis.tick_labels) <= MAX_TICK_LABELS:
            set_ticks(
                range(len(axis.tick_labels)), axis.tick_labels,
                rotation=rotation, fontsize=small
            )


def _draw_annotation_matplotlib(ax, annotation, style):
    from matplotlib.patches import Rectangle
    from matplotlib.transforms import blended_transform_factory

    color = _annotation_color(annotation, style)
    small = style.font_size * 0.85
    x, y = annotation.x, annotation.y
    if annotation.kind == "segment":
        ax.plot(x, y, color=color, linewidth=0.8, zorder=4, label="_nolegend_")
        ax.annotate(
            annotation.text, ((x[0] + x[1]) / 2, (y[0] + y[1]) / 2),
            xytext=(6, 0), textcoords="offset points", va="center",
            color=color, fontsize=small
        )
    elif annotation.kind == "region":
        x_open, y_open = x[0] is None, y[0] is None
        transform = blended_transform_factory(
            ax.transAxes if x_open else ax.transData,
            ax.transAxes if y_open else ax.transData
        )
        x0, x1 = (0, 1) if x_open else x
        y0, y1 = (0, 1) if y_open else y
        ax.add_patch(Rectangle(
            (x0, y0), x1 - x0, y1 - y0, transform=transform, facecolor=color,
            alpha=0.12, linewidth=0, zorder=1
        ))
    elif annotation.kind == "box":
        from matplotlib.patches import FancyBboxPatch

        ax.add_patch(FancyBboxPatch(
            (x[0], y[0]), x[1] - x[0], y[1] - y[0], fill=False,
            boxstyle=f"round,pad=0,rounding_size={BOX_RADIUS}",
            edgecolor=style.ink, linewidth=1.0, linestyle="--", zorder=4
        ))
    elif annotation.kind == "vline":
        ax.axvline(x[0], color=color, linewidth=0.8, linestyle="--", zorder=2)
        ax.text(
            x[0], 0.99, f" {annotation.text}", va="top", ha="left",
            color=color, fontsize=small,
            transform=blended_transform_factory(ax.transData, ax.transAxes)
        )
    else:
        ax.annotate(
            annotation.text, (x[0], y[0]), xytext=(6, 6),
            textcoords="offset points", color=color, fontsize=small
        )


def draw_plotly(description, style=None, logo=None, logo_location=None,
                width=None, height=None, **kwargs):
    """Draw a plot description with Plotly.

    Every point shows its values when hovered, the references of the points
    to network objects are the last entry of their :code:`customdata`. The
    whole description is stored in :code:`figure.layout.meta["tespy"]`.

    Parameters
    ----------
    description : tespy.plotting.description.PlotDescription
        The plot.

    style : str, Style, optional
        Style of the plot, the default style if not given.

    logo : bool, optional
        Show the logo and the information block.

    logo_location : str, optional
        Location of the logo, see
        :py:data:`tespy.plotting.settings.LOGO_LOCATIONS`.

    width, height : int, optional
        Size of the figure in pixels.

    kwargs
        Passed on to the drawing of special plot kinds.

    Returns
    -------
    plotly.graph_objects.Figure
    """
    if description.kind == "property_diagram":
        from tespy.plotting.cycles import _draw_property_diagram_plotly
        return _draw_property_diagram_plotly(
            description, style=style, logo=logo, logo_location=logo_location,
            width=width, height=height, **kwargs
        )

    go = _require("plotly.graph_objects", "plotly")

    style = get_style(style)
    logo, location = _resolve(logo, logo_location)
    figure = go.Figure(layout=style.plotly_layout(width, height))
    labels = _legend_labels(description)
    for series, label in zip(description.series, labels):
        figure.add_trace(_plotly_trace(series, label, style, description))
    _set_axes_plotly(figure, description)
    cells = [s for s in description.series if s.kind == "cells"]
    if cells:
        frameless = {
            "showgrid": False, "showline": False, "ticks": "",
            "constrain": "domain"
        }
        # square cells whatever room the labels take: the axes are locked
        # to each other. The first view is the autoscaled one, a button to
        # restore it would only duplicate autoscale
        figure.update_layout(
            xaxis=frameless,
            yaxis={
                **frameless, "scaleanchor": "x", "scaleratio": 1,
                "constraintoward": "top"
            },
            modebar={"remove": ["resetScale2d"]}
        )
        # Plotly widens the margins for the tick labels only when it draws,
        # after the height followed from the width of the plot area: they
        # are estimated here, so that the matrix fills the plot area
        margin = figure.layout.margin
        figure.update_layout(margin={
            "l": max(margin.l, _tick_label_room(description.y_axis, style)),
            "b": max(margin.b, _tick_label_room(description.x_axis, style)),
        })
        for series in cells:
            for color, path in _cell_paths(series, style):
                figure.add_shape(
                    type="path", path=path, xref="x", yref="y",
                    fillcolor=color, line={"width": 0}, layer="below"
                )
    for annotation in description.annotations:
        _draw_annotation_plotly(figure, annotation, style)
    if description.title:
        figure.update_layout(title={"text": f"<b>{description.title}</b>", "x": 0.02})
    figure.update_layout(
        showlegend=sum(label is not None for label in labels) > 1,
        meta={"tespy": description.to_dict()}
    )
    corner = _choose_corner(description, location)
    entries = [label for label in labels if label is not None]
    lines = _info_lines(description.info) if logo else None
    if logo and corner == "right":
        _add_plotly_logo_beside_legend(
            figure, style, lines, entries,
            colorbar=any(s.kind in ("heatmap", "contour") for s in description.series)
            or description.y2_axis is not None,
            square=cells[0] if cells else None
        )
    elif corner != "right" and (logo or len(entries) > 1):
        _add_plotly_block(
            figure, style, corner, lines, entries,
            background=any(s.z is not None for s in description.series)
        )
    if cells:
        # square cells: the height follows from the width of the plot area
        margin = figure.layout.margin
        plot_width = figure.layout.width - margin.l - margin.r
        rows, columns = len(cells[0].y), len(cells[0].x)
        figure.update_layout(
            height=plot_width * rows / columns + margin.t + margin.b
        )
    return figure


def _tick_label_room(axis, style):
    """Estimated pixels the tick labels and the title of an axis of a
    matrix take beside the plot area."""
    labels = axis.tick_labels if len(axis.tick_labels or ()) <= MAX_TICK_LABELS else []
    longest = max((len(label) for label in labels), default=0)
    return longest * TICK_FONT_PX * 0.62 + style.font_size * PX_PER_PT * 1.5 + 12


def _cell_paths(series, style):
    """SVG paths of the cells of a matrix in data coordinates, one path with
    a rounded square per cell for every color in use."""
    gap, radius = CELL_GAP, CELL_RADIUS
    paths = {}
    for i, row in enumerate(series.z):
        for j, kind in enumerate(row):
            x0, x1 = series.x[j] - 0.5 + gap, series.x[j] + 0.5 - gap
            y0, y1 = series.y[i] - 0.5 + gap, series.y[i] + 0.5 - gap
            paths.setdefault(kind, []).append(
                f"M {x0 + radius},{y0} L {x1 - radius},{y0} "
                f"Q {x1},{y0} {x1},{y0 + radius} L {x1},{y1 - radius} "
                f"Q {x1},{y1} {x1 - radius},{y1} L {x0 + radius},{y1} "
                f"Q {x0},{y1} {x0},{y1 - radius} L {x0},{y0 + radius} "
                f"Q {x0},{y0} {x0 + radius},{y0} Z"
            )
    colors = _cell_colors(style)
    return [(colors[kind], " ".join(parts)) for kind, parts in sorted(paths.items())]


def _hovertemplate(series, description):
    lines = [f"<b>{series.name}</b>"] if series.name else []
    if series.fields:
        for i, key in enumerate(series.fields):
            unit = series.units.get(key) or ""
            lines.append(f"{key} = %{{customdata[{i}]:.4g}} {unit}".rstrip())
    elif series.kind == "cells":
        lines = ["%{text}"]
    elif series.kind in ("heatmap", "contour"):
        z_title = description.z_axis.title if description.z_axis else "value"
        lines += [
            f"{description.x_axis.title} = %{{x:.4g}}",
            f"{description.y_axis.title} = %{{y:.4g}}",
            f"{z_title} = %{{z:.4g}}",
        ]
    else:
        lines += [
            f"{description.x_axis.title} = %{{x:.4g}}",
            f"{description.y_axis.title} = %{{y:.4g}}",
        ]
    return "<br>".join(lines) + "<extra></extra>"


def _customdata(series):
    if not series.fields and series.references is None:
        return None
    columns = [list(values) for values in series.fields.values()]
    references = series.references or [series.reference] * len(series.x)
    return [
        [column[i] for column in columns] + [references[i]]
        for i in range(len(series.x))
    ]


def _plotly_trace(series, label, style, description):
    import plotly.graph_objects as go

    common = {
        "yaxis": "y2" if series.secondary and description.y2_axis is not None else "y",
        "name": label or series.name, "showlegend": label is not None,
        "legendgroup": series.group or series.name,
        "meta": {"reference": series.reference, "role": series.role},
        "hovertemplate": _hovertemplate(series, description),
    }
    if series.kind == "cells":
        # the cells are drawn as rounded shapes, see _cell_paths: a heat
        # map has no rounded cells. This invisible one shows the hover text
        rows = description.y_axis.tick_labels or series.y
        columns = description.x_axis.tick_labels or series.x
        return go.Heatmap(
            x=series.x, y=series.y, z=series.z, opacity=0, showscale=False,
            text=[[f"<b>{row}</b><br>{column}" for column in columns] for row in rows],
            **common
        )
    if series.kind in ("heatmap", "contour"):
        trace = go.Heatmap if series.kind == "heatmap" else go.Contour
        colorbar = {"outlinewidth": 0}
        if description.z_axis is not None:
            colorbar["title"] = {"text": description.z_axis.title}
        extra = {"xgap": 2, "ygap": 2} if series.kind == "heatmap" else {}
        return trace(
            x=series.x, y=series.y, z=series.z,
            colorscale=style.colorscale(), colorbar=colorbar, **common, **extra
        )
    mode = {"line": "lines", "markers": "markers", "line+markers": "lines+markers"}
    color = _series_color(series, style)
    return go.Scatter(
        x=series.x, y=series.y, mode=mode[series.kind],
        line={"color": color, "width": 2.5, "dash": series.dash or style.dash(series.slot)},
        marker={
            "color": color, "size": 9,
            "symbol": series.marker or style.marker(series.slot),
            "line": {"color": style.surface, "width": 1.5}
        },
        customdata=_customdata(series), **common
    )


def _draw_matplotlib_grid(descriptions, axes=None, columns=2, style=None, logo=None,
                         logo_location=None):
    """Draw several plot descriptions as panels of one matplotlib figure.

    Parameters
    ----------
    descriptions : list
        The plots, one per panel.

    axes : list, optional
        Axes to draw into, one per plot. A new figure with :code:`columns`
        panels per row if not given.

    columns : int
        Panels per row of a new figure.

    style : str, Style, optional
        Style of the plots.

    logo : bool, optional
        Show the logo and the information block, in the last panel.

    logo_location : str, optional
        Corner of the logo in the last panel.

    Returns
    -------
    list
        The axes of the panels.
    """
    import math

    from matplotlib import pyplot as plt

    descriptions = list(descriptions)
    style = get_style(style)
    if axes is None:
        rows = math.ceil(len(descriptions) / columns)
        with plt.rc_context(style.rc_params()):
            figure, grid = plt.subplots(
                rows, columns, figsize=(6.5 * columns, 4.5 * rows),
                layout="constrained", facecolor=style.surface, squeeze=False
            )
        axes = list(grid.flat)
        for ax in axes[len(descriptions):]:
            ax.set_axis_off()
    else:
        axes = list(axes)
    if len(axes) < len(descriptions):
        msg = f"Give one axes per plot, {len(descriptions)} in total."
        raise ValueError(msg)
    for number, (ax, description) in enumerate(zip(axes, descriptions)):
        last = number == len(descriptions) - 1
        draw_matplotlib(
            description, ax=ax, style=style, logo=logo if last else False,
            logo_location=logo_location
        )
    return axes[:len(descriptions)]


def _draw_plotly_grid(descriptions, columns=2, style=None, logo=None, logo_location=None,
                     width=None, height=None):
    """Draw several plot descriptions as panels of one Plotly figure.

    Series of the same name in several panels share one legend entry.
    Annotations of the plots are not drawn.

    Parameters
    ----------
    descriptions : list
        The plots, one per panel.

    columns : int
        Panels per row.

    style : str, Style, optional
        Style of the plots.

    logo : bool, optional
        Show the logo and the information block.

    logo_location : str, optional
        Corner of the logo, the default places it beside the legend.

    width, height : int, optional
        Size of the figure in pixels, by default one and a half times the
        width of :py:data:`tespy.plotting.style.PLOTLY_SIZE` and 360 pixels
        per row.

    Returns
    -------
    plotly.graph_objects.Figure
    """
    import math

    subplots = _require("plotly.subplots", "plotly")

    descriptions = list(descriptions)
    style = get_style(style)
    logo, location = _resolve(logo, logo_location)
    rows = math.ceil(len(descriptions) / columns)
    secondary = any(d.y2_axis is not None for d in descriptions)
    figure = subplots.make_subplots(
        rows=rows, cols=columns,
        subplot_titles=[d.title for d in descriptions],
        horizontal_spacing=0.16 if secondary else 0.1,
        vertical_spacing=0.12 if rows > 1 else 0.2,
        specs=[[{"secondary_y": secondary}] * columns for _ in range(rows)],
    )
    layout = style.plotly_layout(width or PLOTLY_SIZE[0] * 3 // 2, height or 360 * rows)
    for key in ("xaxis", "yaxis"):
        axis = layout.pop(key)
        figure.update_xaxes(axis) if key == "xaxis" else figure.update_yaxes(axis)
    figure.update_layout(layout)
    figure.update_annotations(font={"color": style.ink, "size": style.font_size * PX_PER_PT})

    shown = set()
    entries = []
    for number, description in enumerate(descriptions, start=1):
        row, column = (number - 1) // columns + 1, (number - 1) % columns + 1
        for series, label in zip(description.series, _legend_labels(description)):
            if label is not None and label in shown:
                label = None
            if label is not None:
                shown.add(label)
                entries.append(label)
            trace = _plotly_trace(series, label, style, description)
            figure.add_trace(
                trace, row=row, col=column,
                secondary_y=secondary and series.secondary
            )
        x_settings, y_settings = _axis_settings(description.x_axis), _axis_settings(description.y_axis)
        figure.update_xaxes(x_settings, row=row, col=column)
        figure.update_yaxes(y_settings, row=row, col=column, **(
            {"secondary_y": False} if secondary else {}
        ))
        if secondary and description.y2_axis is not None:
            y2_settings = _axis_settings(description.y2_axis)
            y2_settings.update({"showgrid": False, "zeroline": False})
            figure.update_yaxes(y2_settings, row=row, col=column, secondary_y=True)
    figure.update_layout(
        showlegend=bool(entries),
        meta={"tespy": [d.to_dict() for d in descriptions]}
    )
    if logo and location in ("auto", "right"):
        # the secondary axes of the right column take room like a color bar
        _add_plotly_logo_beside_legend(
            figure, style, _info_lines(descriptions[-1].info), entries,
            colorbar=secondary
        )
    elif logo:
        _add_plotly_block(figure, style, location, _info_lines(descriptions[-1].info))
    _space_columns(figure, columns, GRID_GAP_PX[secondary])
    return figure


def _space_columns(figure, columns, gap_px):
    """Columns of panels a fixed number of pixels apart, which the axes
    titles and tick labels between them need. The titles of the panels move
    with their columns."""
    margin = figure.layout.margin
    plot_width = figure.layout.width - margin.l - margin.r
    gap = min(gap_px / plot_width, 0.5)
    width = (1 - (columns - 1) * gap) / columns
    for column in range(columns):
        old = figure.get_subplot(1, column + 1).xaxis.domain
        new = (column * (width + gap), column * (width + gap) + width)
        figure.update_xaxes(domain=new, col=column + 1)
        for title in figure.layout.annotations:
            if title.xref == "paper" and abs(title.x - (old[0] + old[1]) / 2) < 1e-6:
                title.x = (new[0] + new[1]) / 2


def _set_axes_plotly(figure, description):
    for name, axis in (("xaxis", description.x_axis), ("yaxis", description.y_axis)):
        figure.update_layout({name: _axis_settings(axis)})
    if description.y2_axis is not None:
        settings = _axis_settings(description.y2_axis)
        settings.update({
            "overlaying": "y", "side": "right", "showgrid": False,
            "zeroline": False
        })
        figure.update_layout(yaxis2=settings)


def _axis_settings(axis):
    """Plotly settings of an axis of a plot description."""
    import math

    settings = {"title": {"text": axis.title}, "type": axis.scale}
    if axis.range is not None:
        settings["range"] = (
            [math.log10(v) for v in axis.range] if axis.scale == "log"
            else list(axis.range)
        )
    if axis.tick_labels:
        # numbered positions with labels; a reversed axis keeps its
        # direction when the view is autoscaled
        reverse = axis.range is not None and axis.range[0] > axis.range[1]
        settings = {
            "title": {"text": axis.title}, "type": "linear",
            "autorange": "reversed" if reverse else True,
            "tickvals": list(range(len(axis.tick_labels))),
            "ticktext": list(axis.tick_labels),
            "showticklabels": len(axis.tick_labels) <= MAX_TICK_LABELS,
            "tickfont": {"size": TICK_FONT_PX},
        }
    return settings


def _draw_annotation_plotly(figure, annotation, style):
    color = _annotation_color(annotation, style)
    font = {"color": color, "size": style.font_size * PX_PER_PT * 0.85}
    x, y = annotation.x, annotation.y
    if annotation.kind == "segment":
        figure.add_shape(
            type="line", x0=x[0], x1=x[1], y0=y[0], y1=y[1],
            line={"color": color, "width": 1}
        )
        figure.add_annotation(
            x=(x[0] + x[1]) / 2, y=(y[0] + y[1]) / 2, text=annotation.text,
            showarrow=False, xanchor="left", xshift=6, font=font
        )
    elif annotation.kind == "region":
        x_open, y_open = x[0] is None, y[0] is None
        figure.add_shape(
            type="rect", xref="paper" if x_open else "x",
            yref="paper" if y_open else "y",
            x0=0 if x_open else x[0], x1=1 if x_open else x[1],
            y0=0 if y_open else y[0], y1=1 if y_open else y[1],
            fillcolor=color, opacity=0.12, line={"width": 0}, layer="below"
        )
    elif annotation.kind == "box":
        x0, x1, y0, y1, r = x[0], x[1], y[0], y[1], BOX_RADIUS
        figure.add_shape(
            type="path", xref="x", yref="y",
            path=(
                f"M {x0 + r},{y0} L {x1 - r},{y0} Q {x1},{y0} {x1},{y0 + r} "
                f"L {x1},{y1 - r} Q {x1},{y1} {x1 - r},{y1} L {x0 + r},{y1} "
                f"Q {x0},{y1} {x0},{y1 - r} L {x0},{y0 + r} "
                f"Q {x0},{y0} {x0 + r},{y0} Z"
            ),
            line={"color": style.ink, "width": 1.2, "dash": "dash"},
            fillcolor="rgba(0,0,0,0)"
        )
    elif annotation.kind == "vline":
        figure.add_shape(
            type="line", xref="x", yref="paper", x0=x[0], x1=x[0], y0=0,
            y1=1, line={"color": color, "width": 1, "dash": "dash"}
        )
        figure.add_annotation(
            x=x[0], y=1, xref="x", yref="paper", text=annotation.text,
            showarrow=False, xanchor="left", yanchor="top", font=font
        )
    else:
        figure.add_annotation(
            x=x[0], y=y[0], text=annotation.text, showarrow=False,
            xanchor="left", yanchor="bottom", xshift=6, yshift=6, font=font
        )


def _add_plotly_logo_beside_legend(figure, style, lines, entries, colorbar=False,
                                  square=None):
    """Add the logo and the information lines above the legend of a Plotly
    figure, in the margin right of the plot area.

    Parameters
    ----------
    figure : plotly.graph_objects.Figure
        The figure.

    style : Style
        Decides the logo variant and the text colors.

    lines : list
        Lines of text, drawn below the logo and above the legend.

    entries : list
        Labels of the legend, an empty list for a figure without legend.

    colorbar : bool
        The figure has a color bar, which the block is placed next to.

    square : Series, optional
        Matrix with square cells in the figure. Its axes can be smaller
        than the plot area, the block is then placed next to the axes.
    """
    font_px = style.font_size * PX_PER_PT
    info_px = font_px * 0.75
    logo_px = LOGO_WIDTH_PT * PX_PER_PT
    shown = entries if len(entries) > 1 else []
    # widths of text are estimated, Plotly reports none before drawing
    block_px = max(
        [logo_px]
        + [len(line) * info_px * 0.55 for line in lines]
        + [len(label) * font_px * 0.6 + 45 for label in shown]
    )
    offset_px = 110 if colorbar else 12
    margin = figure.layout.margin
    figure.update_layout(margin={"r": max(margin.r or 0, offset_px + block_px + 12)})
    width = figure.layout.width or PLOTLY_SIZE[0]
    height = figure.layout.height or PLOTLY_SIZE[1]
    plot_width = width - (margin.l or 0) - figure.layout.margin.r
    plot_height = height - (margin.t or 0) - (margin.b or 0)

    if square is not None:
        # the matrix takes the width of the plot area, its height follows
        plot_height = plot_width * len(square.y) / len(square.x)
    xref, yref = ("x domain", "y domain") if square is not None else ("paper", "paper")

    # the height of the logo and its lines is known, the height of the
    # legend is not: the legend follows below them
    x = 1 + offset_px / plot_width
    size_y = logo_px / _logo_aspect(style.logo) / plot_height
    gap = 4 / plot_height
    lines_height = len(lines) * info_px * 1.3 / plot_height
    figure.add_layout_image(
        source=_logo_data_uri(style.logo), xref=xref, yref=yref, x=x,
        y=1, sizex=logo_px / plot_width, sizey=size_y, sizing="contain",
        xanchor="left", yanchor="top", layer="above"
    )
    figure.add_annotation(
        x=x, y=1 - size_y - gap, xref=xref, yref=yref,
        showarrow=False, text="<br>".join(lines), align="left",
        xanchor="left", yanchor="top",
        font={"color": style.ink_secondary, "size": info_px}
    )
    figure.update_layout(legend={
        "x": x, "y": 1 - size_y - lines_height - 4 * gap, "xanchor": "left",
        "yanchor": "top", "tracegroupgap": 0
    })


def _add_plotly_block(figure, style, location, lines, entries=(), background=False):
    """Add the block of legend, logo and information lines to a corner of
    the plot area of a Plotly figure.

    The parts are stacked as in matplotlib, see
    :py:func:`tespy.plotting.branding.add_logo`, and share one left edge.
    Their sizes are fixed in pixels, so the figure keeps its size and is
    scaled as a whole where it is shown smaller.

    Parameters
    ----------
    figure : plotly.graph_objects.Figure
        The figure.

    style : Style
        Decides the logo variant and the text colors.

    location : str
        Corner of the plot area.

    lines : list, None
        Lines of text, drawn below the logo, None for no logo.

    entries : list
        Labels of the legend, the legend joins the block if it has more than
        one.

    background : bool
        Put the block into a box of the surface color, for plots with filled
        areas.
    """
    margin = figure.layout.margin
    plot_width = figure.layout.width - margin.l - margin.r
    plot_height = figure.layout.height - margin.t - margin.b
    font_px = style.font_size * PX_PER_PT
    info_px, legend_px = font_px * 0.75, font_px * LEGEND_FONT
    shown = entries if len(entries) > 1 else []
    logo_w = LOGO_WIDTH_PT * PX_PER_PT if lines is not None else 0
    lines = lines or []
    # Plotly reports no sizes of text before drawing, they are estimated
    heights = {
        "legend": len(shown) * (legend_px * 1.4 + 5) + 4 if shown else 0,
        "logo": logo_w / _logo_aspect(style.logo) if logo_w else 0,
        "lines": len(lines) * info_px * 1.3,
    }
    block_w = max(
        [logo_w]
        + [len(line) * info_px * 0.6 for line in lines]
        + [45 + len(label) * legend_px * 0.62 for label in shown]
    )
    # with a logo, one box holds the whole block: an image of the box with
    # the logo in it, legend and lines lie on top of it
    boxed = background and logo_w
    pad = 4 if boxed else 0
    upper = location.startswith("upper")
    x = (
        0.99 - (block_w + pad) / plot_width if location.endswith("right")
        else 0.01 + pad / plot_width
    )
    anchor = "top" if upper else "bottom"
    fill = style.surface if background and not boxed else "rgba(0,0,0,0)"
    names = [name for name in ("legend", "logo", "lines") if heights[name]]
    edge = 0.99 - pad / plot_height if upper else 0.01 + pad / plot_height
    for name in names if upper else reversed(names):
        if name == "legend":
            # the legend draws its entries with an inner padding of 5 px
            figure.update_layout(legend={
                "x": x - 5 / plot_width, "y": edge, "xanchor": "left",
                "yanchor": anchor, "font": {"size": legend_px},
                "itemwidth": 30, "tracegroupgap": 0, "bgcolor": fill
            })
        elif name == "logo" and not boxed:
            figure.add_layout_image(
                source=_logo_data_uri(style.logo), xref="paper", yref="paper",
                x=x, y=edge, sizex=logo_w / plot_width,
                sizey=heights["logo"] / plot_height, sizing="contain",
                xanchor="left", yanchor=anchor, layer="above"
            )
        elif name == "lines":
            figure.add_annotation(
                x=x, y=edge, xref="paper", yref="paper", showarrow=False,
                text="<br>".join(lines), align="left", xanchor="left",
                yanchor=anchor, bgcolor=fill,
                font={"color": style.ink_secondary, "size": info_px}
            )
        step = (heights[name] + 4) / plot_height
        edge += -step if upper else step
    if boxed:
        block_h = sum(heights[name] + 4 for name in names) - 4
        logo_top = heights["legend"] + 4 if heights["legend"] else 0
        box_w, box_h = block_w + 2 * pad, block_h + 2 * pad
        svg = (
            f"<svg xmlns='http://www.w3.org/2000/svg' "
            f"xmlns:xlink='http://www.w3.org/1999/xlink' width='{box_w:.1f}' "
            f"height='{box_h:.1f}' viewBox='0 0 {box_w:.1f} {box_h:.1f}'>"
            f"<rect width='100%' height='100%' fill='{style.surface}' fill-opacity='0.85'/>"
            f"<image x='{pad}' y='{pad + logo_top:.1f}' width='{logo_w:.1f}' "
            f"height='{heights['logo']:.1f}' xlink:href='{_logo_data_uri(style.logo)}'/></svg>"
        )
        figure.add_layout_image(
            source=f"data:image/svg+xml;base64,{base64.b64encode(svg.encode()).decode()}",
            xref="paper", yref="paper", x=x - pad / plot_width,
            y=0.99 if upper else 0.01,
            sizex=box_w / plot_width, sizey=box_h / plot_height, sizing="stretch",
            xanchor="left", yanchor=anchor, layer="above"
        )
