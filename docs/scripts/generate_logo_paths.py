"""Convert the shipped logos to path data that matplotlib draws as vectors.

matplotlib cannot embed an SVG file, it would draw the logo as a raster image.
This script writes :code:`src/tespy/data/logos/logo_tespy_<variant>.json` next
to each logo SVG: the outline of every visible shape with transforms applied,
arcs as Bézier curves, y pointing up, with its fill and stroke. Run it after
changing a logo SVG, it needs the package :code:`svgelements`:

.. code-block:: bash

    python docs/scripts/generate_logo_paths.py
"""
import json
from pathlib import Path

from svgelements import SVG
from svgelements import Arc
from svgelements import Close
from svgelements import CubicBezier
from svgelements import Line
from svgelements import Move
from svgelements import Path as SvgPath
from svgelements import QuadraticBezier
from svgelements import Shape

LOGOS = Path(__file__).resolve().parents[2] / "src" / "tespy" / "data" / "logos"
# matplotlib.path.Path codes
MOVETO, LINETO, CURVE3, CURVE4, CLOSEPOLY = 1, 2, 3, 4, 79


def _color(color, opacity):
    if color is None or color.value is None:
        return None
    alpha = color.alpha / 255 * opacity
    if alpha == 0:
        return None
    return f"#{color.red:02x}{color.green:02x}{color.blue:02x}{round(alpha * 255):02x}"


def _outline(shape, height):
    vertices, codes = [], []

    def add(points, code):
        for point in points:
            vertices.append([round(point.x, 3), round(height - point.y, 3)])
            codes.append(code)

    for segment in SvgPath(shape).segments():
        if isinstance(segment, Move):
            add([segment.end], MOVETO)
        elif isinstance(segment, Close):
            add([segment.end], CLOSEPOLY)
        elif isinstance(segment, Line):
            add([segment.end], LINETO)
        elif isinstance(segment, QuadraticBezier):
            add([segment.control, segment.end], CURVE3)
        elif isinstance(segment, CubicBezier):
            add([segment.control1, segment.control2, segment.end], CURVE4)
        elif isinstance(segment, Arc):
            for curve in segment.as_cubic_curves():
                add([curve.control1, curve.control2, curve.end], CURVE4)
    return vertices, codes


def convert(source):
    svg = SVG.parse(source, reify=True)
    width, height = svg.width, svg.height
    shapes = []
    for element in svg.elements():
        if not isinstance(element, Shape):
            continue
        if element.values.get("visibility") == "hidden" or element.values.get("display") == "none":
            continue
        opacity = float(element.values.get("opacity", 1))
        fill = _color(element.fill, float(element.values.get("fill-opacity", 1)) * opacity)
        stroke = _color(element.stroke, float(element.values.get("stroke-opacity", 1)) * opacity)
        stroke_width = element.implicit_stroke_width if stroke else 0
        if fill is None and (stroke is None or stroke_width == 0):
            continue
        vertices, codes = _outline(element, height)
        if not vertices:
            continue
        shapes.append({
            "vertices": vertices, "codes": codes, "fill": fill, "stroke": stroke,
            "stroke_width": round(stroke_width, 4),
            "joinstyle": element.values.get("stroke-linejoin", "miter"),
            "capstyle": {"butt": "butt", "round": "round", "square": "projecting"}[
                element.values.get("stroke-linecap", "butt")
            ],
        })
    return {"width": width, "height": height, "shapes": shapes}


def main():
    for source in sorted(LOGOS.glob("logo_tespy_*.svg")):
        target = source.with_suffix(".json")
        target.write_text(json.dumps(convert(str(source)), separators=(",", ":")), encoding="utf-8")
        print(target)


if __name__ == "__main__":
    main()
