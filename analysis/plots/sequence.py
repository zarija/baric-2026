"""Draw Figure 3d–f from the regional fits, origin estimate and arrival lags.

The site sketch uses an independent coordinate system. No point is registered
to a building, and the site geometry does not enter the location estimates.
The article supplies the caption, including the map attribution and links.
"""

import json
from datetime import datetime, timedelta
from io import BytesIO
from pathlib import Path

from matplotlib import get_data_path
from pypdf import PdfReader
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from study_inputs import EVENTS, ROOT, event_times, table

OUTLINES = ROOT / "data/geography/site_outlines.json"
COLOUR = {
    "A": "#225882",
    "B": "#6843A0",
    "B′": "#9B500D",
    "C": "#007369",
    "D": "#B34317",
    "E": "#225882",
}
INK, SLATE, GRID, ZERO, TICK = "#182c3c", "#435d70", "#dae4eb", "#92aab9", "#708b9c"
WHITE = "#ffffff"


def inputs():
    points = {
        r["event"]: (float(r["east_m"]), float(r["north_m"]))
        for r in table("regional_fits")
        if r["selection"] == "nominal"
        and r["variant"] == "base"
        and r["event"] in ("A", "C", "D", "E")
    }
    points["B"] = (0.0, 0.0)
    clock, elapsed = event_times()
    return points, clock, elapsed


def line(c, x, y, x2, y2, colour, width):
    c.setStrokeColor(HexColor(colour))
    c.setLineWidth(width)
    c.line(x, y, x2, y2)


def label(c, x, y, text, size, colour=INK, font="R", align=0, clear=False):
    width = pdfmetrics.stringWidth(text, font, size)
    x -= width * align
    if clear:
        c.setFillColor(HexColor(WHITE))
        c.rect(x - 1.6, y - 1.8, width + 3.2, size + 2.4, fill=1, stroke=0)
    c.setFillColor(HexColor(colour))
    c.setFont(font, size)
    c.drawString(x, y, text)


def marker(c, x, y, event, size):
    colour = COLOUR[event]
    hollow = event in ("A", "B′")
    c.setLineWidth(1.4 if hollow else 0.9)
    c.setStrokeColor(HexColor(colour if hollow else WHITE))
    c.setFillColor(HexColor(WHITE if hollow else colour))
    if event == "D":
        half = 0.92 * size
        c.rect(x - half, y - half, 2 * half, 2 * half, stroke=1, fill=1)
    elif event == "B′":
        path = c.beginPath()
        path.moveTo(x, y + size)
        path.lineTo(x + size, y)
        path.lineTo(x, y - size)
        path.lineTo(x - size, y)
        path.close()
        c.drawPath(path, stroke=1, fill=1)
    else:
        c.circle(x, y, size, stroke=1, fill=1)


def positions(c, points):
    left, right = 48, 297
    scale = (right - left) / 900

    def x(east):
        return left + (east + 650) * scale

    def y(north):
        return 249 + north * scale

    low, high = y(-200), y(200)
    label(c, 11, 319, "(d)   Approximate relative locations from seismic waves", 9.1, INK, "H")
    for east in range(-600, 201, 200):
        line(c, x(east), low, x(east), high, GRID if east else ZERO, 0.45 if east else 0.78)
        label(c, x(east), low - 11, str(east).replace("-", "−"), 8, SLATE, align=0.5)
    for north in range(-200, 201, 100):
        line(c, left, y(north), right, y(north), GRID if north else ZERO, 0.45 if north else 0.78)
        label(c, left - 5, y(north) - 2.7, str(north).replace("-", "−"), 8, SLATE, align=1)
    c.setStrokeColor(HexColor(ZERO))
    c.setLineWidth(0.6)
    c.rect(left, low, right - left, high - low, stroke=1, fill=0)
    label(c, (left + right) / 2, low - 23, "East of B (m)", 8.5, align=0.5)
    c.saveState()
    c.translate(13, (high + low) / 2)
    c.rotate(90)
    label(c, 0, 0, "North of B (m)", 8.5, align=0.5)
    c.restoreState()

    # The bracket spans the mean westward component of C and D relative to B.
    west = (points["C"][0] + points["D"][0]) / 2
    ybar = y(-63)
    line(c, x(west), ybar, x(0), ybar, SLATE, 0.68)
    for end in (x(west), x(0)):
        line(c, end, ybar - 2.8, end, ybar + 2.8, SLATE, 0.75)
    label(
        c, x(west / 2), ybar - 2.9, f" ≈ {-west / 1000:.1f} km ", 8.3, SLATE, align=0.5, clear=True
    )
    shifts = {
        "A": (-7.2, -3.1, 1),
        "B": (7, -3.2, 0),
        "C": (-7, -3.3, 1),
        "D": (7, -3.3, 0),
        "E": (6.6, -2.8, 0),
    }
    for event, (dx, dy, align) in shifts.items():
        east, north = points[event]
        marker(c, x(east), y(north), event, 4.05)
        label(c, x(east) + dx, y(north) + dy, event, 9.6, COLOUR[event], "H", align, True)


def site(c):
    """Adapt ImStevan's block outlines (Wikimedia Commons, CC BY-SA 4.0).

    https://commons.wikimedia.org/wiki/File:Map_of_Prva_iskra.svg
    OpenStreetMap contributors. The river and road are simplified for context.
    """
    label(c, 319, 319, "(e)   Schematic of the Prva Iskra site", 9.1, INK, "H")
    left, right, bottom, top = 319, 505, 168, 306
    scale = (right - left) / 910

    def point(x, y):
        return left + (x - 24) * scale, top - (y - 42) * scale

    def path(segments, *, closed=True):
        """A start point, then endpoints or cubic control points and endpoint."""
        p = c.beginPath()
        p.moveTo(*point(*segments[0]))
        for v in segments[1:]:
            if len(v) == 2:
                p.lineTo(*point(*v))
            elif len(v) == 6:
                p.curveTo(*point(*v[:2]), *point(*v[2:4]), *point(*v[4:]))
            else:
                raise ValueError("Expected a line or cubic segment")
        if closed:
            p.close()
        return p

    c.saveState()
    clip = c.beginPath()
    clip.rect(left, bottom, right - left, top - bottom)
    c.clipPath(clip, stroke=0)
    c.setFillColor(HexColor("#f8f8f5"))
    c.rect(left, bottom, right - left, top - bottom, stroke=0, fill=1)
    river = path(
        [
            (-10, 62),
            (195, 113, 270, 189, 543, 225),
            (692, 235, 771, 268, 1035, 251),
            (1035, 139),
            (806, 139, 545, 129, 409, 49),
            (327, -37),
            (-10, -37),
        ]
    )
    c.setFillColor(HexColor("#c4e1eb"))
    c.drawPath(river, stroke=0, fill=1)
    blocks = json.loads(OUTLINES.read_text(encoding="utf8"))
    assert len(blocks) == 2
    c.setLineJoin(1)
    c.setLineWidth(0.68)
    c.setDash(2.35, 1.7)
    c.setFillColor(HexColor("#dce0df"))
    c.setStrokeColor(HexColor("#6c7477"))
    for block in blocks:
        c.drawPath(path(block), fill=1, stroke=1)
    c.setDash()
    road = path(
        [(-50, 751), (206, 705, 474, 716, 625, 634), (739, 592, 886, 442, 1020, 384)], closed=False
    )
    c.setStrokeColor(HexColor("#c8c4b9"))
    c.setLineWidth(1.55)
    c.drawPath(road, stroke=1, fill=0)
    c.restoreState()
    c.setStrokeColor(HexColor("#abbac2"))
    c.setLineWidth(0.55)
    c.rect(left, bottom, right - left, top - bottom, stroke=1, fill=0)
    c.saveState()
    c.translate(*point(488, 157))
    c.rotate(-11)
    label(c, 0, -2, "Sava", 8.8, "#2e5e78", align=0.5)
    c.restoreState()
    for x, y, text in [(306, 312, "Block B"), (591, 315, "Block A")]:
        label(c, *point(x, y), text, 8, "#354349", "H", 0.5)
    label(c, *point(427, 611), "Barič", 8.9, "#565e63", align=0.5)
    nx, ny = point(853, 373)
    label(c, nx, ny + 12, "N", 7.8, INK, "H", 0.5)
    line(c, nx, ny - 5, nx, ny + 8, INK, 0.78)
    for dx in (-2.7, 2.7):
        line(c, nx + dx, ny + 1, nx, ny + 8, INK, 0.9)

    # Approximate map scale from corresponding road junctions and a 500 ft
    # scale bar. In outline units 152.4 m spans about 202 / 2.26 = 89.4 units.
    x, y = left + 10, bottom + 12
    width = 500 * scale / 1.71
    line(c, x, y, x + width, y, INK, 1.15)
    for end in (x, x + width):
        line(c, end, y - 0.55, end, y + 3.5, INK, 1)
    label(c, x + width / 2, y + 5.3, "≈ 500 m", 8.2, align=0.5)


def sequence(c, clock, elapsed):
    left, right = 87, 493
    start = int(clock["A"]) // 60 * 60
    midnight = datetime(2026, 12, 12)
    local = (midnight + timedelta(seconds=round(clock["A"]))).strftime("%H:%M:%S")
    label(c, 11, 166, f"(f)   Elapsed time since A ({local} CET) in min:s", 9.1, INK, "H")
    label(c, left - 9, 90, "Local time (CET)", 8, SLATE, align=1)

    def at(t):
        return left + float(t - start) / 900 * (right - left)

    for t in range(start, start + 901, 60):
        x = at(t)
        tick = midnight + timedelta(seconds=t)
        major = tick.minute % 2 == 0
        if major:
            line(c, x, 105, x, 143, "#dce6eb", 0.48)
            label(c, x, 90, tick.strftime("%H:%M"), 8.05, SLATE, align=0.5)
        for y in (139, 108):
            half = 2.9 if major else 1.75
            line(c, x, y - half, x, y + half, TICK if major else ZERO, 0.65 if major else 0.47)
    for y, name in [(139, "Eastern group"), (108, "Western group")]:
        label(c, left - 9, y - 3, name, 8.2, INK, "H", 1)
        line(c, left, y, right, y, ZERO, 0.72)
    ends = {}
    for event in EVENTS:
        x = at(clock[event])
        y = 108 if event in ("C", "D") else 139
        marker(c, x, y, event, 4)
        minutes, seconds = divmod(elapsed[event], 60)
        text = ("+" if elapsed[event] else "") + f"{minutes}:{seconds:02d}"
        offset = pdfmetrics.stringWidth(event, "H", 9.2) + 4
        width = offset + pdfmetrics.stringWidth(text, "R", 8.35)
        x1 = x - width / 2 + {"A": 3, "B": -12, "B′": 12, "E": -2}.get(event, 0)
        assert x1 >= ends.get(y, 0) + 4, f"Overlapping labels at {event}"
        ends[y] = x1 + width
        c.setFillColor(HexColor(WHITE))
        c.rect(x1 - 1.2, y + 7.4, width + 2.4, 9.9, stroke=0, fill=1)
        label(c, x1, y + 9, event, 9.2, COLOUR[event], "H")
        label(c, x1 + offset, y + 9, text, 8.35)


def sequence_page():
    """Render the lower half of Figure 3 directly with its final panel labels."""
    for key, name in [("R", "DejaVuSans.ttf"), ("H", "DejaVuSans-Bold.ttf")]:
        font = str(Path(get_data_path()) / "fonts/ttf" / name)
        pdfmetrics.registerFont(TTFont(key, font))
    points, clock, elapsed = inputs()
    buffer = BytesIO()
    c = Canvas(buffer, pagesize=(518, 261), invariant=1)
    c.setTitle("Barič: approximate relative locations and sequence")
    c.setAuthor("Barič study")
    c.setSubject(
        "Panel (e) adapted from ImStevan, Map of Prva iskra, via BBC. "
        "Map data © OpenStreetMap contributors. Adaptation under CC BY-SA 4.0."
    )
    c.translate(0, -83)
    c.saveState()
    c.translate(0, 17)
    positions(c, points)
    site(c)
    c.restoreState()
    sequence(c, clock, elapsed)
    c.showPage()
    c.save()
    return PdfReader(buffer).pages[0]
