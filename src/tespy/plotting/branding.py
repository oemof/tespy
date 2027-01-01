# -*- coding: utf-8

"""TESPy logo and information block of plots.

This file is part of project TESPy (github.com/oemof/tespy). It's copyrighted
by the contributors recorded in the version control history of the file,
available from its original location tespy/plotting/branding.py

SPDX-License-Identifier: MIT
"""
import base64
import functools
import importlib.metadata
import io
import json
import os

import tespy
from tespy.plotting.settings import _resolve
from tespy.plotting.style import get_style

#: Width of the logo in points.
LOGO_WIDTH_PT = 60.0
#: Font size of legend entries relative to the font size of the style.
LEGEND_FONT = 0.9
#: Variants of the TESPy logo, for light and for dark surfaces.
LOGO_VARIANTS = ("light", "dark")
#: The last shapes of the logo are its mark, the ring with the symbol.
MARK_SHAPES = 5
#: x and y limits that leave the same margin on all sides of the logo, with
#: and without its lettering.
LOGO_LIMITS = {True: ((-5, 902), (4, 285)), False: ((-5, 295), (4, 285))}


def _logo_path(variant="light", fmt="svg"):
    """Path of a logo file shipped with TESPy.

    Parameters
    ----------
    variant : str
        :code:`"light"` for light and :code:`"dark"` for dark surfaces.

    fmt : str
        :code:`"svg"`, or :code:`"json"` for the outlines of its shapes,
        which matplotlib draws as vectors.
    """
    if variant not in LOGO_VARIANTS:
        msg = f"The logo variant is 'light' or 'dark', not {variant}."
        raise ValueError(msg)
    if fmt not in ("svg", "json"):
        msg = f"The logo format is 'svg' or 'json', not {fmt}."
        raise ValueError(msg)
    return os.path.join(tespy.__datapath__, "logos", f"logo_tespy_{variant}.{fmt}")


#: Media types of the logo files by extension.
LOGO_MEDIA_TYPES = {
    ".png": "image/png", ".jpg": "image/jpeg", ".jpeg": "image/jpeg",
    ".svg": "image/svg+xml",
}


def _logo_file(logo):
    """File of a logo: the SVG of a TESPy variant or the given file."""
    if logo in LOGO_VARIANTS:
        return _logo_path(logo)
    path = os.fspath(logo)
    if os.path.splitext(path)[1].lower() not in LOGO_MEDIA_TYPES:
        msg = (
            f"The logo {path} is not a supported file, use one of "
            f"{', '.join(LOGO_MEDIA_TYPES)}."
        )
        raise ValueError(msg)
    return path


def _logo_data_uri(logo="light"):
    """The logo as data URI, for HTML output.

    Parameters
    ----------
    logo : str
        :code:`"light"`, :code:`"dark"` or the path of a logo file, see
        :py:class:`tespy.plotting.style.Style`.
    """
    path = _logo_file(logo)
    media_type = LOGO_MEDIA_TYPES[os.path.splitext(path)[1].lower()]
    with open(path, "rb") as f:
        encoded = base64.b64encode(f.read()).decode()
    return f"data:{media_type};base64,{encoded}"


@functools.lru_cache(maxsize=8)
def _logo_image(logo="light"):
    """A logo file as image array for matplotlib.

    An SVG logo is rasterized with the optional package :code:`cairosvg`.
    """
    from matplotlib.image import imread

    path = _logo_file(logo)
    if not path.lower().endswith(".svg"):
        return imread(path)
    try:
        import cairosvg
    except ImportError:
        msg = (
            "matplotlib draws an SVG logo with cairosvg: install it with "
            "'pip install cairosvg' or use a PNG logo."
        )
        raise ImportError(msg) from None
    # wide enough to stay sharp at the width of the logo in print
    png = cairosvg.svg2png(url=path, output_width=600)
    return imread(io.BytesIO(png), format="png")


def _logo_aspect(logo="light"):
    """Width over height of the logo."""
    path = _logo_file(logo)
    if path.lower().endswith(".svg"):
        # read from the SVG itself, so that Plotly needs no rasterizer
        from xml.etree import ElementTree

        root = ElementTree.parse(path).getroot()
        if root.get("viewBox"):
            _, _, width, height = (float(v) for v in root.get("viewBox").replace(",", " ").split())
            return width / height
        return float(root.get("width").rstrip("px")) / float(root.get("height").rstrip("px"))
    height, width = _logo_image(logo).shape[:2]
    return width / height


def _info_lines(lines=None):
    """Lines of the information block: the TESPy version and user lines.

    Parameters
    ----------
    lines : str, list, optional
        Further lines.
    """
    if isinstance(lines, str):
        lines = [lines]
    return [f"TESPy {importlib.metadata.version('tespy')}"] + list(lines or [])


@functools.lru_cache(maxsize=2)
def _logo_shapes(variant):
    """Outlines of the shapes of a TESPy logo variant, y pointing up."""
    with open(_logo_path(variant, "json"), encoding="utf-8") as f:
        return json.load(f)


def _logo_patches(shapes, transform, scale):
    from matplotlib.patches import PathPatch
    from matplotlib.path import Path

    return [
        PathPatch(
            Path(shape["vertices"], shape["codes"]),
            facecolor=shape["fill"] or "none", edgecolor=shape["stroke"] or "none",
            linewidth=shape["stroke_width"] * scale, joinstyle=shape["joinstyle"],
            capstyle=shape["capstyle"], transform=transform
        )
        for shape in shapes
    ]


def _logo_artist(logo):
    """The logo as offset box for matplotlib: the TESPy logos as vector
    paths, other logos as image. Its gid is :code:`"logo"`."""
    from matplotlib.offsetbox import DrawingArea
    from matplotlib.offsetbox import OffsetImage
    from matplotlib.transforms import Affine2D

    if logo not in LOGO_VARIANTS:
        image = _logo_image(logo)
        # the offset image scales with the resolution of the figure itself
        artist = OffsetImage(image, zoom=LOGO_WIDTH_PT / image.shape[1], interpolation="hanning")
        # the subclass adds no state, swapping the class keeps the image
        artist.image.__class__ = _unsampled_bbox_image()
        artist.set_gid("logo")
        return artist
    data = _logo_shapes(logo)
    scale = LOGO_WIDTH_PT / data["width"]
    area = DrawingArea(LOGO_WIDTH_PT, data["height"] * scale)
    transform = Affine2D().scale(scale) + area.get_transform()
    for patch in _logo_patches(data["shapes"], transform, scale):
        area.add_artist(patch)
    area.set_gid("logo")
    return area


def plot_tespy_logo(variant="light", text=True, width=4.0):
    """Draw the TESPy logo as a matplotlib figure of its own.

    Parameters
    ----------
    variant : str
        :code:`"light"` for light and :code:`"dark"` for dark surfaces.

    text : bool
        Draw the lettering next to the mark.

    width : float
        Width of the figure in inches, its height follows from the logo.

    Returns
    -------
    matplotlib.axes.Axes
    """
    from matplotlib import pyplot as plt

    shapes = _logo_shapes(variant)["shapes"]
    shapes = shapes if text else shapes[-MARK_SHAPES:]
    x, y = LOGO_LIMITS[bool(text)]
    size = x[1] - x[0], y[1] - y[0]
    figure = plt.figure(figsize=(width, width * size[1] / size[0]), facecolor="none")
    ax = figure.add_axes((0, 0, 1, 1), xlim=x, ylim=y, aspect="equal")
    ax.axis("off")
    for patch in _logo_patches(shapes, ax.transData, 72 * width / size[0]):
        ax.add_patch(patch)
    return ax


def _plot_area(figure):
    """Width and height of the plot area of a Plotly figure in pixels."""
    layout, margin = figure.layout, figure.layout.margin
    return layout.width - margin.l - margin.r, layout.height - margin.t - margin.b


def _box_uri(width, height, fill, opacity=1, content=""):
    """A filled box as SVG data URI. Plotly draws shapes above images, so
    the box below a logo is an image as well."""
    svg = (
        "<svg xmlns='http://www.w3.org/2000/svg' "
        "xmlns:xlink='http://www.w3.org/1999/xlink' "
        f"viewBox='0 0 {width:.1f} {height:.1f}' preserveAspectRatio='none'>"
        f"<rect width='100%' height='100%' fill='{fill}' fill-opacity='{opacity}'/>"
        f"{content}</svg>"
    )
    return f"data:image/svg+xml;base64,{base64.b64encode(svg.encode()).decode()}"


@functools.cache
def _unsampled_bbox_image():
    """Image class that vector output (SVG, PDF) embeds with all its pixels.

    matplotlib resamples the image of an offset box to the dpi of the output,
    which makes the logo blurry in a scaled SVG. Raster output never asks
    the question and is resampled as before.
    """
    from matplotlib.image import BboxImage

    class UnsampledBboxImage(BboxImage):
        def _check_unsampled_image(self):
            return True

    return UnsampledBboxImage


def add_logo(ax, style=None, location=None, lines=None, logo=True, entries=(),
             background=False):
    """Add the block of legend, logo and information to matplotlib axes.

    Legend and logo share one block, which needs a single free corner of
    the plot.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Axes to draw into.

    style : str, Style, optional
        Style of the plot, decides the logo variant and text colors.

    location : str, optional
        Corner of the axes or :code:`"right"` next to the axes at the top,
        the default location if not given. The automatic location is the
        lower right corner here, the plot functions choose the corner with
        the least data.

    lines : list, optional
        Further lines of the information block, below the TESPy version.

    logo : bool
        Show the logo and the information lines.

    entries : list
        Legend entries above the logo, tuples of a label and the keywords
        of its handle: a :code:`matplotlib.lines.Line2D` for lines and
        markers, a :code:`matplotlib.patches.Rectangle` for keywords with
        a :code:`facecolor`.

    background : bool
        Fill the block with the surface color, for plots with filled areas
        such as heat maps.

    Returns
    -------
    matplotlib.offsetbox.AnchoredOffsetbox
    """
    from matplotlib.lines import Line2D
    from matplotlib.offsetbox import AnchoredOffsetbox
    from matplotlib.offsetbox import DrawingArea
    from matplotlib.offsetbox import HPacker
    from matplotlib.offsetbox import TextArea
    from matplotlib.offsetbox import VPacker
    from matplotlib.patches import Rectangle

    style = get_style(style)
    _, location = _resolve(True, location)
    if location == "auto":
        location = "lower right"
    children = []
    for label, handle in entries:
        area = DrawingArea(24, 9)
        if "facecolor" in handle:
            area.add_artist(Rectangle((1, 0.5), 22, 8, **handle))
        else:
            area.add_artist(Line2D([2, 12, 22], [4.5, 4.5, 4.5], markevery=[1], **handle))
        text = TextArea(label, textprops={
            "color": style.ink_secondary, "fontsize": style.font_size * LEGEND_FONT
        })
        children.append(HPacker(children=[area, text], align="center", pad=0, sep=5))
    if logo:
        if children:
            children.append(DrawingArea(1, 3))
        children.append(_logo_artist(style.logo))
        children.append(TextArea("\n".join(_info_lines(lines)), textprops={
            "color": style.ink_secondary, "fontsize": style.font_size * 0.65
        }))
    placement = {"loc": location, "borderpad": 0.4}
    if location == "right":
        placement = {
            "loc": "upper left", "bbox_to_anchor": (1.02, 1),
            "bbox_transform": ax.transAxes, "borderpad": 0
        }
    box = AnchoredOffsetbox(
        frameon=background, pad=0.3,
        child=VPacker(children=children, align="left", pad=0, sep=2),
        **placement
    )
    box.patch.set(facecolor=style.surface, edgecolor="none", alpha=0.85)
    box.set_zorder(5)
    ax.add_artist(box)
    return box
