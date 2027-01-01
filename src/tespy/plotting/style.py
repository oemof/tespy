# -*- coding: utf-8

"""Styles for all plots of TESPy.

A :py:class:`Style` holds colors and line styles by their role in a plot
(surface, ink, hot side, cold side, categories, ...). The matplotlib
settings, the colormaps, the Plotly layout and the CoolPlot theme of a plot
are all derived from the same style, so that plots of different kinds look
alike.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location tespy/plotting/style.py

SPDX-License-Identifier: MIT
"""
import dataclasses
import os
import tomllib
from dataclasses import dataclass
from dataclasses import field

#: Marker names of a style and their matplotlib symbols, the names are the
#: ones Plotly uses.
MARKERS = {
    "circle": "o",
    "square": "s",
    "diamond": "D",
    "triangle-up": "^",
    "triangle-down": "v",
    "cross": "P",
    "x": "X",
    "pentagon": "p",
}

#: Dash names of a style and their matplotlib line styles, the names are the
#: ones Plotly uses.
DASHES = {
    "solid": "-",
    "dash": "--",
    "dashdot": "-.",
    "dot": ":",
}

#: Size of new Plotly figures in pixels: the width of the text column of the
#: documentation, where a figure is scaled as a whole like an image.
PLOTLY_SIZE = (640, 440)
PLOTLY_MARGIN = {"l": 70, "r": 30, "t": 50, "b": 60}
PX_PER_PT = 4 / 3

_COLOR_ROLES = (
    "surface", "ink", "ink_secondary", "muted", "grid", "frame", "hot",
    "cold", "cycle", "invalid"
)
_COLORMAPS = ("sequential", "diverging", "scale")
_COLOR_LISTS = ("categorical",) + _COLORMAPS
#: Number of colors a named matplotlib colormap is sampled with.
_COLORMAP_SAMPLES = 9


def _to_hex(color):
    if isinstance(color, str) and color.startswith("#"):
        digits = color[1:].lower()
        if len(digits) == 3:
            digits = "".join(d * 2 for d in digits)
        if len(digits) == 6 and all(d in "0123456789abcdef" for d in digits):
            return f"#{digits}"
    from matplotlib.colors import to_hex
    return to_hex(color)


@dataclass(frozen=True)
class Style:
    r"""
    Colors, markers, line styles and fonts of a plot, by their role.

    Parameters
    ----------
    name : str
        Name the style is registered under.

    surface, ink, ink_secondary, muted, grid, frame : str
        Background, main text, secondary text (ticks, legend), recessive
        marks, grid lines and the axes frame.

    categorical : tuple
        Colors of categories (fluids, components, series) in a fixed order.

    hot, cold : str
        Hot and cold side of heat exchangers.

    cycle : str
        Process lines and state points in property diagrams.

    invalid : str
        Marks and areas outside the valid range of data.

    sequential : tuple, str
        Colors of the colormap of filled areas such as contours and heat
        maps, from light to dark in every style.

    diverging : tuple, str
        Colors of the diverging colormap with a neutral midpoint.

    scale : tuple, str
        Colors of the colormap of points and lines colored by a value,
        rising in lightness like viridis, so that every value stands out on
        the surface.

    The colormaps take a list of colors or the name of a matplotlib
    colormap, e.g. :code:`"viridis"`, which is sampled into colors.

    isolines : dict
        Isoline color per quantity (:code:`"T"`, :code:`"p"`, :code:`"h"`,
        :code:`"s"`, :code:`"rho"`, :code:`"u"`) in property diagrams,
        :code:`None` to use the categorical colors with dashes.

    markers : tuple
        Marker per category slot, see :py:data:`MARKERS`.

    dashes : tuple
        Dash per category slot, see :py:data:`DASHES`.

    font_family : tuple
        Fonts in order of preference.

    font_size : float
        Base font size in points.

    logo : str
        Variant of the TESPy logo, :code:`"light"` or :code:`"dark"`, or the
        path of an own logo file (PNG, JPG or SVG). matplotlib draws an SVG
        logo with the optional package :code:`cairosvg`.

    Example
    -------
    >>> from tespy.plotting.style import get_style
    >>> company = get_style("tespy").derive("company", cycle="#00395B")
    >>> company.cycle
    '#00395b'
    >>> company.surface == get_style("tespy").surface
    True
    """

    name: str
    surface: str
    ink: str
    ink_secondary: str
    muted: str
    grid: str
    frame: str
    categorical: tuple
    hot: str
    cold: str
    cycle: str
    invalid: str
    sequential: tuple
    diverging: tuple
    scale: tuple
    isolines: dict = field(default=None, hash=False)
    markers: tuple = (
        "circle", "square", "diamond", "triangle-up", "triangle-down", "cross"
    )
    dashes: tuple = ("solid",)
    font_family: tuple = ("DejaVu Sans", "Arial", "Helvetica", "sans-serif")
    font_size: float = 9.0
    logo: str = "light"

    def __post_init__(self):
        for role in _COLORMAPS:
            if isinstance(getattr(self, role), str):
                object.__setattr__(self, role, self._sample_colormap(getattr(self, role)))
        for role in _COLOR_ROLES:
            object.__setattr__(self, role, _to_hex(getattr(self, role)))
        for role in _COLOR_LISTS:
            colors = tuple(_to_hex(c) for c in getattr(self, role))
            object.__setattr__(self, role, colors)
        if not self.categorical:
            msg = f"Style {self.name}: give at least one categorical color."
            raise ValueError(msg)
        for role in _COLORMAPS:
            if len(getattr(self, role)) < 2:
                msg = f"Style {self.name}: the {role} colormap needs two colors."
                raise ValueError(msg)
        if self.isolines is not None:
            isolines = {k: _to_hex(v) for k, v in dict(self.isolines).items()}
            object.__setattr__(self, "isolines", isolines)
        for role, options in (("markers", MARKERS), ("dashes", DASHES)):
            values = tuple(getattr(self, role))
            unknown = [v for v in values if v not in options]
            if not values or unknown:
                msg = (
                    f"Style {self.name}: unknown {role[:-1]} {unknown}, use "
                    f"{', '.join(options)}."
                )
                raise ValueError(msg)
            object.__setattr__(self, role, values)
        object.__setattr__(self, "font_family", tuple(self.font_family) or ("",))
        object.__setattr__(self, "logo", os.fspath(self.logo))

    @property
    def dark(self):
        """The surface is dark, e.g. for the themes of Plotly and CoolPlot."""
        red, green, blue = (int(self.surface[i:i + 2], 16) / 255 for i in (1, 3, 5))
        return 0.2126 * red + 0.7152 * green + 0.0722 * blue < 0.5

    def _sample_colormap(self, name):
        import matplotlib
        from matplotlib.colors import to_hex

        try:
            colormap = matplotlib.colormaps[name]
        except KeyError:
            msg = f"Style {self.name}: {name} is not a matplotlib colormap."
            raise ValueError(msg) from None
        steps = [i / (_COLORMAP_SAMPLES - 1) for i in range(_COLORMAP_SAMPLES)]
        return tuple(to_hex(colormap(step)) for step in steps)

    def derive(self, name, **changes):
        """Copy of the style under a new name with some roles changed."""
        return dataclasses.replace(self, name=name, **changes)

    def color(self, slot):
        """Categorical color of a slot, the colors repeat after the last."""
        return self.categorical[slot % len(self.categorical)]

    def marker(self, slot):
        """Marker name of a slot."""
        return self.markers[slot % len(self.markers)]

    def dash(self, slot):
        """Dash name of a slot."""
        return self.dashes[slot % len(self.dashes)]

    def to_dict(self):
        """The style as plain data, e.g. for a TOML or JSON file."""
        data = dataclasses.asdict(self)
        for key, value in data.items():
            if isinstance(value, tuple):
                data[key] = list(value)
        return data

    @classmethod
    def from_dict(cls, data):
        """Create a style from plain data.

        With the key :code:`based_on` the data only need the roles that
        differ from that registered style.
        """
        data = dict(data)
        based_on = data.pop("based_on", None)
        if based_on is not None:
            name = data.pop("name", based_on)
            return get_style(based_on).derive(name, **data)
        return cls(**data)

    @classmethod
    def from_toml(cls, path):
        """Create a style from a TOML file, see :py:meth:`from_dict`."""
        with open(path, "rb") as f:
            return cls.from_dict(tomllib.load(f))

    def colormap(self, kind="sequential"):
        """matplotlib colormap of the style.

        Parameters
        ----------
        kind : str
            :code:`"sequential"` for filled areas, :code:`"scale"` for points
            and lines colored by a value or :code:`"diverging"`.
        """
        from matplotlib.colors import LinearSegmentedColormap

        colors = self._colormap_colors(kind)
        name = self.name if kind == "sequential" else f"{self.name}_{kind}"
        return LinearSegmentedColormap.from_list(name, colors)

    def colorscale(self, kind="sequential"):
        """Plotly colorscale of the style, see :py:meth:`colormap`."""
        colors = self._colormap_colors(kind)
        n = len(colors) - 1
        return [[i / n, color] for i, color in enumerate(colors)]

    def _colormap_colors(self, kind):
        if kind not in _COLORMAPS:
            msg = f"The colormap kind is one of {', '.join(_COLORMAPS)}, not {kind}."
            raise ValueError(msg)
        return getattr(self, kind)

    def plotly_layout(self, width=None, height=None):
        """Plotly layout of the style, e.g. for :code:`fig.update_layout`.

        Parameters
        ----------
        width, height : int, optional
            Size of the figure in pixels.
        """
        width, height = width or PLOTLY_SIZE[0], height or PLOTLY_SIZE[1]
        font_px = self.font_size * PX_PER_PT
        axis = {
            "gridcolor": self.grid, "linecolor": self.frame, "showline": True,
            "zeroline": False, "tickfont": {"color": self.ink_secondary},
            "title": {"font": {"color": self.ink}}, "ticks": "outside",
            "tickcolor": self.frame
        }
        return {
            "width": width, "height": height, "margin": dict(PLOTLY_MARGIN),
            "paper_bgcolor": self.surface, "plot_bgcolor": self.surface,
            "font": {
                "family": ", ".join(self.font_family), "color": self.ink,
                "size": font_px
            },
            "colorway": list(self.categorical),
            "xaxis": dict(axis), "yaxis": dict(axis),
            "hoverlabel": {
                "bgcolor": self.surface, "bordercolor": self.frame,
                "font": {"color": self.ink}
            },
            "legend": {
                "bgcolor": "rgba(0,0,0,0)", "font": {"color": self.ink_secondary}
            },
            "hovermode": "closest",
        }

    def rc_params(self):
        """matplotlib settings of the style.

        Plain matplotlib plots take the fonts, colors and the color cycle of
        the style with :code:`plt.style.use(style.rc_params())` or inside
        :code:`plt.rc_context(style.rc_params())`.
        """
        from cycler import cycler

        # matplotlib picks the first installed font of a generic family
        # silently, while every missing font of font.family is logged
        generic = self.font_family[-1]
        if generic not in ("serif", "sans-serif", "monospace"):
            generic = "sans-serif"
        fonts = [f for f in self.font_family if f != generic]
        return {
            "font.family": generic,
            f"font.{generic}": fonts,
            "font.size": self.font_size,
            "axes.titlesize": self.font_size * 1.15,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.labelsize": self.font_size,
            "axes.labelcolor": self.ink,
            "axes.edgecolor": self.frame,
            "axes.linewidth": 0.8,
            "axes.facecolor": self.surface,
            "axes.grid": True,
            "axes.axisbelow": True,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.facecolor": self.surface,
            "savefig.facecolor": self.surface,
            "text.color": self.ink,
            "xtick.color": self.frame,
            "ytick.color": self.frame,
            "xtick.labelcolor": self.ink_secondary,
            "ytick.labelcolor": self.ink_secondary,
            "xtick.labelsize": self.font_size * 0.9,
            "ytick.labelsize": self.font_size * 0.9,
            "grid.color": self.grid,
            "grid.linewidth": 0.5,
            "axes.prop_cycle": cycler(color=list(self.categorical)),
            "lines.linewidth": 2.0,
            "lines.markersize": 5.5,
            "legend.frameon": False,
            "legend.fontsize": self.font_size * 0.9,
            "legend.labelcolor": self.ink_secondary,
        }


TESPY = Style(
    name="tespy",
    surface="#ffffff",
    ink="#14212b",
    ink_secondary="#4d5a64",
    muted="#b0b7bd",
    grid="#e4e8eb",
    frame="#b9c1c7",
    categorical=(
        "#1f567d", "#b97800", "#00876b", "#b4568c", "#3a8fc4", "#6b6b6b"
    ),
    hot="#c64b0c",
    cold="#1f567d",
    cycle="#1f567d",
    invalid="#d03b3b",
    sequential=("#dde8f2", "#a9c6dd", "#5f94bd", "#1f567d", "#0e2f47"),
    scale=("#26215c", "#1f567d", "#13757a", "#2f8a4c", "#7a8a14", "#a88400"),
    diverging=("#1f567d", "#8fb3d1", "#efefef", "#d9956a", "#a14a00"),
    isolines={
        "T": "#e3a597", "p": "#c3aad3", "h": "#d6bd84", "s": "#9fb8d6",
        "rho": "#8fc7bf", "u": "#c4c4c4"
    },
)

TESPY_DARK = Style(
    name="tespy-dark",
    surface="#161b1f",
    ink="#f1f4f6",
    ink_secondary="#c2cad0",
    muted="#5c656c",
    grid="#272e34",
    frame="#465058",
    categorical=(
        "#5f9fd6", "#e69f00", "#1fb58a", "#d98cb5", "#7cc4ef", "#9a9a9a"
    ),
    hot="#e2674a",
    cold="#5f9fd6",
    cycle="#5f9fd6",
    invalid="#e66767",
    sequential=("#d0dfec", "#a9c6dd", "#6fa3cc", "#3f7fb3", "#1e5585"),
    scale=("#6a6fd0", "#3f8fd0", "#1fa597", "#69b95a", "#cfd246", "#fbe960"),
    diverging=("#3f8fd0", "#2f5478", "#3a3d40", "#7a4a2a", "#e2674a"),
    isolines={
        "T": "#8a5a50", "p": "#6e5c80", "h": "#7d6c45", "s": "#4f6680",
        "rho": "#3f706a", "u": "#5c5c5c"
    },
    logo="dark",
)

TESPY_PAPER = Style(
    name="tespy-paper",
    surface="#ffffff",
    ink="#000000",
    ink_secondary="#333333",
    muted="#b3b3b3",
    grid="#d9d9d9",
    frame="#000000",
    categorical=("#000000", "#1f567d", "#555555", "#959595"),
    hot="#000000",
    cold="#1f567d",
    cycle="#1f567d",
    invalid="#7a7a7a",
    sequential=("#f4f4f4", "#bdbdbd", "#737373", "#252525"),
    scale=("#a0a0a0", "#7a7a7a", "#555555", "#333333", "#1a1a1a"),
    diverging=("#1f567d", "#8fa9bf", "#f7f7f7", "#d9956a", "#a14a00"),
    isolines=None,
    dashes=("solid", "dash", "dashdot", "dot"),
    font_family=(
        "DejaVu Serif", "Times New Roman", "Liberation Serif", "serif"
    ),
)

_REGISTRY = {s.name: s for s in (TESPY, TESPY_PAPER, TESPY_DARK)}

#: Names of the styles that ship with TESPy.
SHIPPED_STYLES = tuple(_REGISTRY)


def register_style(style, overwrite=False):
    """Register a style under its name.

    Parameters
    ----------
    style : Style
        The style.

    overwrite : bool
        Replace a registered style of the same name.
    """
    if style.name in _REGISTRY and not overwrite:
        msg = (
            f"A style named {style.name} exists, pass overwrite=True to "
            "replace it."
        )
        raise ValueError(msg)
    _REGISTRY[style.name] = style


def available_styles():
    """Names of the registered styles."""
    return list(_REGISTRY)


def get_style(style=None):
    """Return a style.

    Parameters
    ----------
    style : str, Style, optional
        Name of a registered style or a style, the default style if
        :code:`None` (see :py:func:`tespy.plotting.settings.set_defaults`).

    Returns
    -------
    Style
    """
    if isinstance(style, Style):
        return style
    if style is None:
        from tespy.plotting.settings import get_defaults
        style = get_defaults()["style"]
    try:
        return _REGISTRY[style]
    except KeyError:
        msg = (
            f"There is no style named {style}, the registered styles are "
            f"{', '.join(_REGISTRY)}."
        )
        raise KeyError(msg) from None
