"""Figure 1. Geographic coverage of the daily seismograms and pressure records."""

import json
import xml.etree.ElementTree as ET

import matplotlib as mpl
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

from plots.figure_style import save
from site_geometry import project
from study_inputs import ROOT, read_csv, table

GEOGRAPHY = ROOT / "data/geography/receiver_geography.json"


INK, BLUE, GREEN, ORANGE = "#142f43", "#185586", "#007369", "#b34317"
BORDER, WATER, SEA, PAPER, SERBIA = "#a2adb0", "#85b7cc", "#d8edf6", "#f8f8f5", "#e9f1ea"
STYLE = {
    "font.family": "DejaVu Sans",
    "font.size": 8.0,
    "pdf.fonttype": 42,
    "text.color": INK,
    "axes.edgecolor": "#97aab1",
    "axes.linewidth": 0.55,
    "lines.solid_capstyle": "round",
    "path.simplify": False,
}


def coords(line):
    return project(*np.asarray(line).T)


def load_sites():
    points = {
        r["station"]: project(float(r["lon"]), float(r["lat"]))
        for r in read_csv("data/rsz/stations.csv")
    }
    seismic = {r["station"]: float(r["distance_km"]) for r in table("chart_primary")}
    assert len(seismic) == 7
    for code, km in seismic.items():
        assert abs(np.linalg.norm(points[code]) - km) < 0.001, code
    # Use the centroids of the channels used in the array fits. In particular,
    # IPH4 and ICH1 are excluded, exactly as in the analysis.
    base = ROOT / "data/pressure"
    sources = {
        "IZH": ("CEEIN.RO.IZH{}.--.BDF.xml", "1234", 214),
        "IBH": ("R1.IBH{}.xml", "123456", 504),
        "IPH": ("R1.IPH{}.xml", "123", 517),
        "PSZI": ("HN.PSZI{}.xml", "1234", 364),
        "ICH": ("OE.ICH{}.xml", "234", 496),
        "IGH": ("RO.IGH{}.xml", "1234", 669),
    }
    for code, (fmt, selected, km) in sources.items():
        members = []
        for i in selected:
            tree = ET.parse(base / fmt.format(i))
            (ch,) = tree.findall(".//{*}Station[@code='%s']/{*}Channel[@code='BDF']" % (code + i))
            members.append([float(ch.findtext("{*}" + key)) for key in ("Longitude", "Latitude")])
        points[code] = project(*np.mean(members, axis=0))
        assert round(np.linalg.norm(points[code])) == km, code
    return points


def label(ax, xy, s, dx=0, dy=0, ha="center", colour=INK, size=8.1, bold=False, **kw):
    # Render only the white halo as a path so the labels stay searchable in the PDF.
    style = dict(
        textcoords="offset points",
        ha=ha,
        va="center",
        color=colour,
        size=size,
        weight="bold" if bold else "normal",
        **kw,
    )
    ax.annotate(
        s,
        xy,
        (dx, dy),
        zorder=7.9,
        **style,
        path_effects=[pe.Stroke(linewidth=2, foreground="white", alpha=0.95)],
    )
    return ax.annotate(s, xy, (dx, dy), zorder=8, **style)


def basemap(ax, bounds, local):
    geography = json.loads(GEOGRAPHY.read_text(encoding="utf8"))
    x0, x1, y0, y1 = bounds
    ax.set(xlim=(x0, x1), ylim=(y0, y1), aspect="equal", xticks=[], yticks=[], facecolor=PAPER)
    ax.fill(*coords(geography["Serbia"]), fc=SERBIA, ec="none", zorder=0)
    if not local:
        coast = geography["Black Sea"]
        ax.fill(*coords(coast + [[33, 41], [33, 47]]), fc=SEA, ec="none", zorder=0)
        ax.plot(*coords(coast), lw=0.55, color=WATER, zorder=1)
        adriatic = geography["Adriatic"]
        ax.fill(*coords(adriatic + [[14, 42], [17.5, 42]]), fc=SEA, ec="none", zorder=0)
        ax.plot(*coords(adriatic), lw=0.55, color=WATER, zorder=1)
        for island in geography["islands"]:
            ax.fill(*coords(island), fc=PAPER, ec=WATER, lw=0.43, zorder=1)
    for seg in geography["borders"]:
        ls = (0, (2, 1.5)) if seg["countries"] == ["KOS", "SRB"] else "-"
        ax.plot(*coords(seg["xy"]), color=BORDER, lw=0.64, ls=ls, zorder=1)
    for name, parts in geography["rivers"].items():
        lw = (1.26 if local else 0.84) if name in ("Danube", "Donau") else (0.86 if local else 0.52)
        for part in parts:
            ax.plot(*coords(part), color=WATER, lw=lw, zorder=2)
    ax.plot(0, 0, marker="*", ms=13, mec="white", mew=0.8, mfc=ORANGE, zorder=7)
    # Label the graticule at the intersections with the frame. North is up at Barič.
    meridians = [19, 20, 21] if local else [16, 20, 24, 28]
    parallels = [44, 45] if local else [44, 46, 48]
    for lon in meridians:
        xx, yy = project(lon, np.linspace(41, 51, 250))
        x = np.interp(y0, yy, xx)
        ax.plot([x, x], [y0, y0 - 0.014 * (y1 - y0)], lw=0.55, color=BORDER, clip_on=False)
        ax.annotate(
            f"{lon}°E",
            (x, y0),
            (0, -4.7),
            textcoords="offset points",
            ha="center",
            va="top",
            color="#496071",
            size=7.1,
        )
    for lat in parallels:
        xx, yy = project(np.linspace(12, 33, 250), lat)
        y = np.interp(x0, xx, yy)
        ax.plot([x0, x0 - 0.01 * (x1 - x0)], [y, y], lw=0.55, color=BORDER, clip_on=False)
        ax.annotate(
            f"{lat}°N",
            (x0, y),
            (-4, 0),
            textcoords="offset points",
            ha="right",
            va="center",
            color="#496071",
            size=7.1,
        )


def scale(ax, xy, km):
    x, y = xy
    ax.plot(
        [x, x + km],
        [y, y],
        lw=1.15,
        marker="|",
        ms=4.4,
        mew=1,
        solid_capstyle="butt",
        color=INK,
        zorder=6,
        path_effects=[pe.withStroke(linewidth=2.7, foreground="white")],
    )
    label(ax, (x + km / 2, y), str(km) + " km", 0, 7, size=7.25)


def local_map(ax, sites):
    ax.set_title("(b)   Seismic stations near Barič", loc="left", size=9.0, pad=6, weight="bold")
    basemap(ax, LOCAL, True)
    # City of Belgrade, Knez Mihailova Street, same reference as Fig. 3a.
    city = project(20 + 27 / 60 + 44 / 3600, 44 + 49 / 60 + 14 / 3600)
    ax.plot(*city, "s", color=INK, ms=4.6, mec="white", mew=0.55, zorder=6)
    label(ax, city, "Belgrade", 6, 3, "left", size=7.8)
    label(ax, (0, 0), "Barič", -7, 3, "right", ORANGE, 9.0, True)
    stations = {
        "AVAS": ("Avala", 6, -6, "left"),
        "TRUS": ("Trudelj", 6, 0, "left"),
        "TEKS": ("Tekeriš", 10, -10, "center"),
        "FRGS": ("Fruška Gora", -1, -10, "center"),
        "DIVS": ("Divčibare", 0, -10, "center"),
        "GRUS": ("Gruža", 5, -10, "center"),
        "VRSS": ("Vršački breg", 15, 12, "right"),
    }
    for code, (name, x, y, ha) in stations.items():
        pt = sites[code]
        assert LOCAL[0] < pt[0] < LOCAL[1] and LOCAL[2] < pt[1] < LOCAL[3]
        ax.plot(*pt, "o", ms=6.8, mfc=BLUE, mew=0.85, mec="white", zorder=6)
        label(ax, pt, f"{name} ({code})", x, y, ha, BLUE, 7.7)
    label(ax, (-75, 60), "Danube", colour="#4582a3", size=7.1, fontstyle="italic", rotation=-18)
    scale(ax, (-102, -98), 50)


def regional_map(ax, sites):
    ax.set_title("(a)   Regional infrasound arrays", loc="left", size=9.0, pad=6, weight="bold")
    basemap(ax, REGION, False)
    for x, y, name in [
        (-366, 307, "AUSTRIA"),
        (-218, 114, "CROATIA"),
        (-225, 1, "BOSNIA AND\nHERZEGOVINA"),
        (-101, 245, "HUNGARY"),
        (80, -136, "SERBIA"),
        (274, 233, "ROMANIA"),
        (400, -122, "BULGARIA"),
        (-111, 408, "SLOVAKIA"),
    ]:
        style = dict(
            va="center", ha="center", color="#68797b", size=6.25 if "BOSNIA" in name else 6.65
        )
        ax.text(
            x,
            y,
            name,
            **style,
            zorder=2.9,
            path_effects=[pe.Stroke(linewidth=1.8, foreground=PAPER)],
        )
        ax.text(x, y, name, **style, zorder=3)
    x0, x1, y0, y1 = LOCAL
    ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, ec=BLUE, fc="none", lw=0.85, zorder=4))
    label(ax, (0, 0), "Barič", 0, -11, "center", ORANGE, 8.6, True)
    arrays = {
        "IZH": ("Gura Zlata", 6, 0, "left"),
        "IBH": ("Bucovina", 0, -11, "center"),
        "IPH": ("Ploștina", 0, 11, "center"),
        "PSZI": ("Piszkéstető", 0, -11, "center"),
        "ICH": ("Conrad", 0, 10, "center"),
        "IGH": ("Agigea", -6, 7, "right"),
    }
    for code, (name, x, y, ha) in arrays.items():
        pt = sites[code]
        assert REGION[0] < pt[0] < REGION[1] and REGION[2] < pt[1] < REGION[3]
        ax.plot(*pt, "^", ms=8.4, mfc="white", mec="white", mew=1.2, zorder=5)
        ax.plot(
            *pt,
            "^",
            ms=6.6,
            mfc=GREEN if code in ("IZH", "IBH", "IPH") else "white",
            mec=GREEN,
            mew=1.05,
            zorder=6,
        )
        label(ax, pt, name, x, y, ha, GREEN, 8.1)
    label(ax, (749, 4), "Black Sea", colour="#387895", size=7.25, fontstyle="italic", rotation=71)
    scale(ax, (-413, -149), 200)


LOCAL = (-113, 119, -110, 95)
REGION = (-444, 790, -166, 442)


@mpl.rc_context(STYLE)
def draw_figure():
    sites = load_sites()
    # Size both frames from the projected spans so their scales remain isotropic.
    w = 7.16
    gap, left, right = 0.415, 0.395, 0.025
    panels = [(REGION, regional_map), (LOCAL, local_map)]
    aspect = [(x1 - x0) / (y1 - y0) for (x0, x1, y0, y1), _ in panels]
    height = (w - left - right - gap) / sum(aspect)
    h = height + 0.45
    fig = plt.figure(figsize=(w, h))
    for ratio, (_, draw) in zip(aspect, panels):
        ax = fig.add_axes([left / w, 0.205 / h, ratio * height / w, height / h])
        draw(ax, sites)
        left += ratio * height + gap
    save(fig, "receivers")


if __name__ == "__main__":
    draw_figure()
