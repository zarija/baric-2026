"""Draw the summary illustrations and the link previews for all three pages.

Run python -B run.py web from the release root after generating the analysis
tables. The pictures reuse the inputs of Figures 1–3, simplified for a general
audience. LABELS holds the bilingual text. The viewer preview uses the exported samples.
"""

import json
from base64 import b64decode

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from avala import delay
from check import payload
from plots.chronology import avala_pairs
from plots.receivers import GEOGRAPHY, LOCAL, coords, load_sites
from plots.sequence import COLOUR, inputs
from site_geometry import project
from study_inputs import EVENTS, REFERENCE_SPEED, ROOT, event_lags, sec, table

IMG = ROOT / "web/img"
WIDTH = 5.6  # inches, shared by all pictures so that their text displays at one size
INK, SLATE, GRID = "#182c3c", "#435d70", "#dae4eb"
GROUND, AIR, STAR, AMBER = "#225882", "#007369", "#b34317", "#9b500d"
BORDER, WATER, SEA, LAND, SERBIA = "#a2adb0", "#85b7cc", "#d8edf6", "#f8f8f5", "#e9f1ea"
STYLE = {
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "text.color": INK,
    "axes.edgecolor": "#97aab1",
    "axes.linewidth": 0.6,
    "xtick.color": SLATE,
    "xtick.labelcolor": SLATE,
    "svg.fonttype": "path",  # Draw letters as shapes so that every browser shows the same layout.
    "svg.hashsalt": "baric",  # Reproducible element ids.
}
BELGRADE = project(20 + 27 / 60 + 44 / 3600, 44 + 49 / 60 + 14 / 3600)  # As in Figure 1b.

LABELS = {
    "en": {
        "decimal": ".",
        "explosion": "Explosion",
        "avala": "Avala station",
        "rock": "Through rock: {seconds} s",
        "air": "Through air: {seconds} s",
        "travel": "How the waves travel",
        "records": "What the seismometer records",
        "after": "Seconds after the explosion",
        "ground_wave": "Ground wave",
        "air_wave": "Air wave",
        "edge": "Edge of chart",
        "local_time": "Local time (CET)",
        "belgrade": "Belgrade",
        "danube": "Danube",
        "countries": {
            "SERBIA": (80, -136),
            "ROMANIA": (290, 245),
            "HUNGARY": (-120, 250),
            "BULGARIA": (330, -150),
        },
        "east": "East",
        "west": "West",
        "north": "N",
        "half_km": "about {km} km",
    },
    "sr": {
        "decimal": ",",
        "explosion": "Eksplozija",
        "avala": "Stanica Avala",
        "rock": "Kroz stene: {seconds} s",
        "air": "Kroz vazduh: {seconds} s",
        "travel": "Kako putuju talasi",
        "records": "Šta beleži seizmometar",
        "after": "Sekunde posle eksplozije",
        "ground_wave": "Talas kroz tlo",
        "air_wave": "Talas kroz vazduh",
        "edge": "Ivica zapisa",
        "local_time": "Lokalno vreme (CET)",
        "belgrade": "Beograd",
        "danube": "Dunav",
        "countries": {
            "SRBIJA": (80, -136),
            "RUMUNIJA": (290, 245),
            "MAĐARSKA": (-120, 250),
            "BUGARSKA": (330, -150),
        },
        "east": "Istok",
        "west": "Zapad",
        "north": "S",
        "half_km": "oko {km} km",
    },
}


def number(value, digits, words):
    return f"{value:.{digits}f}".replace(".", words["decimal"])


def clock_ticks(ax, start, end):
    ticks = np.arange(sec(start), end, 120)
    ax.set_xticks(ticks, [f"{int(t) // 3600:02d}:{int(t) % 3600 // 60:02d}" for t in ticks])


def bare(ax):
    """Keep only the time axis."""
    ax.set_yticks([])
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)


def place(ax, xy, text, dx, dy, ha, colour, **kw):
    """Label a point with an offset in points."""
    ax.annotate(
        text, xy, (dx, dy), textcoords="offset points", ha=ha, va="center", color=colour,
        zorder=8, **kw,
    )


def save(fig, name, language):
    IMG.mkdir(exist_ok=True)
    fig.savefig(IMG / f"{name}-{language}.svg", metadata={"Date": None})
    plt.close(fig)


def two_waves(words):
    """Schematic of one explosion recorded twice at Avala, using the paper's wave speeds."""
    distance = next(
        float(r["distance_km"]) for r in table("chart_primary") if r["station"] == "AVAS"
    )
    rock = distance / REFERENCE_SPEED
    air = rock + delay(distance)
    fig, (top, bottom) = plt.subplots(
        2, 1, figsize=(WIDTH, 4.0), height_ratios=[1.45, 1], layout="constrained"
    )
    fig.get_layout_engine().set(hspace=0.12)  # Keep the two panels visibly apart.
    heading = dict(loc="left", fontsize=9.5, weight="bold", color=INK, pad=5)

    # Cross-section: rock below the surface, air above, both paths ending at Avala.
    top.set(xlim=(0, 10), ylim=(-1.25, 1.35))
    top.axis("off")
    top.set_title(words["travel"], **heading)
    top.fill_between([0, 10], -1.25, 0, color="#ebe5dc", lw=0)
    top.fill_between([0, 10], 0, 1.35, color="#f2f7fa", lw=0)
    top.plot([0, 10], [0, 0], color="#a39a8c", lw=0.9)
    x = np.linspace(1.2, 8.8, 200)
    arc = np.sin(np.pi * (x - 1.2) / 7.6)
    paths = [
        (-0.75 * arc, GROUND, words["rock"].format(seconds=number(rock, 1, words)), -0.98),
        (0.9 * arc, AIR, words["air"].format(seconds=f"{air:.0f}"), 1.08),
    ]
    for y, colour, text, text_y in paths:
        top.plot(x[:-6], y[:-6], color=colour, lw=1.6)
        arrow = dict(arrowstyle="-|>", color=colour, lw=1.6)
        top.annotate("", (x[-1], y[-1]), (x[-7], y[-7]), arrowprops=arrow)
        top.text(5, text_y, text, color=colour, ha="center", va="center", weight="bold")
    top.plot(1.2, 0, marker="*", ms=17, mfc=STAR, mec="white", mew=0.9, zorder=5)
    top.text(1.2, -0.28, words["explosion"], ha="center", va="top", color=STAR, weight="bold")
    top.plot(8.8, 0.02, marker="^", ms=11, mfc=INK, mec="white", mew=0.9, zorder=5)
    station = f"{words['avala']}\n{distance:.0f} km"
    top.text(8.8, -0.28, station, ha="center", va="top", linespacing=1.25)

    # The two arrivals on a time axis, joined by a bracket.
    bottom.set(xlim=(-2, 70), ylim=(0, 1.62))
    bare(bottom)
    arrivals = [
        (rock, 1.0, GROUND, "o", words["ground_wave"], "left"),
        (air, 0.62, AIR, "v", words["air_wave"], "right"),
    ]
    for t, height, colour, mark, name, side in arrivals:
        bottom.plot([t, t], [0, height], color=colour, lw=2)
        bottom.plot(t, height, mark, ms=7, mfc=colour, mec="white", mew=0.7, clip_on=False)
        shift = 1.3 if side == "left" else -1.3
        bottom.text(t + shift, height / 2, name, color=colour, va="center", ha=side, weight="bold")
    bottom.plot([rock, rock, air, air], [1.12, 1.3, 1.3, 0.74], color=SLATE, lw=0.8)
    gap = f"{air - rock:.0f} s"
    bottom.text((rock + air) / 2, 1.34, gap, ha="center", va="bottom", weight="bold")
    bottom.set_xticks(range(0, 71, 10))
    bottom.set_xlabel(words["after"], color=SLATE)
    bottom.set_title(words["records"], **heading)
    return fig


def avala_trace(ax, start, end, *, width=0.55, color="#3b5971", fill="#d9e4ec"):
    """Use the same chart columns in the article illustration and the link preview."""
    times, heights, markers = avala_pairs()
    view = (times >= start - 1) & (times <= end + 1)
    ax.set_xlim(start, end)
    ax.fill_between(times[view], 0, heights[view], step="mid", lw=0, color=fill)
    ax.step(times[view], heights[view], where="mid", color=color, lw=width)
    return times, heights, markers


def save_preview(words, language):
    """Avala at thumbnail size, with brackets joining the two peaks of each pair."""
    fig, ax = plt.subplots(figsize=(8, 4.2), dpi=150)
    fig.subplots_adjust(left=0.05, right=0.95, bottom=0.20, top=0.95)
    times, heights, markers = avala_trace(
        ax, sec("03:36:50"), sec("03:53:05"), width=1.25, color=GROUND, fill="#c2d8e7"
    )
    ax.set_ylim(0, 225)
    ax.set_axis_off()
    for event, (_, i, j) in markers.items():
        a, b = times[i], times[j]
        top = max(heights[i], heights[j]) + 23
        ax.plot([a, a, b, b], [heights[i] + 11, top, top, heights[j] + 11], color=SLATE, lw=1.55)
        ax.text((a + b) / 2, top + 4, event, ha="center", va="bottom", weight="bold", fontsize=22)
        ground, = ax.plot(a, heights[i], "o", color=GROUND, ms=13, mec="white", mew=1.2)
        air, = ax.plot(b, heights[j], "v", color=AIR, ms=14, mec="white", mew=1.2)
    fig.legend(
        [ground, air], [words["ground_wave"], words["air_wave"]], loc="lower center",
        ncol=2, frameon=False, fontsize=18, handlelength=1, handletextpad=0.35,
        columnspacing=1.35, borderaxespad=0.7,
    )
    fig.savefig(IMG / f"preview-{language}.png", facecolor="white", metadata={"Software": None})
    plt.close(fig)


def save_viewer_preview():
    """One minute of unfiltered vertical motion at Divčibare around B's arrival."""
    trace = payload(ROOT / "web/figure2.js")["samples"]["BHZ"]
    counts = np.frombuffer(b64decode(trace["data"]), dtype="<i4")
    times = trace["start"] + np.arange(len(counts)) / trace["hz"]
    start, end = sec("03:40:30"), sec("03:41:30")
    view = (times >= start - 0.1) & (times <= end + 0.1)

    fig, ax = plt.subplots(figsize=(8, 4.2), dpi=150)
    fig.subplots_adjust(left=0.055, right=0.945, bottom=0.185, top=0.79)
    ax.plot(times[view], counts[view], color="#2289e6", lw=1.5)
    ax.set(xlim=(start, end), yticks=[])
    ax.margins(y=0.08)
    ax.spines[:].set_visible(False)
    ticks = ["03:40:40", "03:41:00", "03:41:20"]
    ax.set_xticks([sec(t) for t in ticks], ticks)
    ax.tick_params(axis="x", pad=8, length=0, labelsize=17, colors=SLATE)
    ax.grid(axis="x", color="#dfe7ed", lw=0.9)
    ax.text(
        0.5, 1.05, "Divčibare · Ground motion", transform=ax.transAxes,
        ha="center", va="bottom", fontsize=21, weight="bold", color=INK,
    )
    fig.savefig(IMG / "preview-viewer.png", facecolor="white", metadata={"Software": None})
    plt.close(fig)


def avala(words):
    """Figure 2a: the five pairs of peaks on the Avala chart."""
    fig, ax = plt.subplots(figsize=(WIDTH, 2.75), layout="constrained")
    start, end = sec("03:36:30"), sec("03:55:00")
    times, heights, markers = avala_trace(ax, start, end)
    ax.set_ylim(0, 168)
    bare(ax)
    ax.axhline(160, color=SLATE, lw=0.6, ls=(0, (4, 3)))
    ax.text(sec("03:46:10"), 163, words["edge"], color=SLATE, fontsize=8.5, va="bottom")
    for event, (onset, i, j) in markers.items():
        late = times[j]
        bracket = [heights[i] + 6, 182, 182, heights[j] + 8]
        ax.plot([onset, onset, late, late], bracket, color=SLATE, lw=0.7, clip_on=False)
        label = f"{event}\n{late - onset:.0f} s"
        ax.text(
            (onset + late) / 2, 185, label, ha="center", va="bottom", fontsize=8.8,
            weight="bold", linespacing=1.15,
        )
        ax.plot(times[i], heights[i], "o", ms=6, mfc=GROUND, mec="white", mew=0.6, zorder=4)
        ax.plot(late, heights[j], "v", ms=6.5, mfc=AIR, mec="white", mew=0.6, zorder=4)
    # As in Figure 2a: B's RSZ arrival time plus the rounded regional lag of B′.
    b = next(row for row in table("avala_pairs") if row["group"] == "B")
    prime = sec(b["RSZ_pick_CET"]) + round(event_lags()["B′"])
    ax.plot([prime, prime], [0, 128], color=AMBER, lw=1.1, ls=(0, (2.4, 1.8)), zorder=3)
    ax.text(
        prime - 8, 136, "B′", color=AMBER, weight="bold", ha="center", va="center",
        bbox=dict(facecolor="white", edgecolor="none", pad=0.4),
    )
    legend = [
        plt.Line2D([], [], ls="", marker="o", ms=6, mfc=GROUND, mec="white"),
        plt.Line2D([], [], ls="", marker="v", ms=6.5, mfc=AIR, mec="white"),
    ]
    ax.legend(
        legend, [words["ground_wave"], words["air_wave"]], loc="upper left",
        bbox_to_anchor=(0.53, 0.82), frameon=False, handletextpad=0.3, fontsize=8.8,
    )
    clock_ticks(ax, "03:38:00", end)
    ax.set_xlabel(words["local_time"], color=SLATE)
    return fig


def basemap(ax, bounds, geography, sea):
    """Figure 1 background without the graticule."""
    x0, x1, y0, y1 = bounds
    ax.set(xlim=(x0, x1), ylim=(y0, y1), aspect="equal", xticks=[], yticks=[], facecolor=LAND)
    ax.fill(*coords(geography["Serbia"]), fc=SERBIA, ec="none", zorder=0)
    if sea:
        coast = geography["Black Sea"]
        ax.fill(*coords(coast + [[33, 41], [33, 47]]), fc=SEA, ec="none", zorder=0)
        ax.plot(*coords(coast), lw=0.55, color=WATER, zorder=1)
    for segment in geography["borders"]:
        ls = (0, (2, 1.5)) if segment["countries"] == ["KOS", "SRB"] else "-"
        ax.plot(*coords(segment["xy"]), color=BORDER, lw=0.65, ls=ls, zorder=1)
    for name, parts in geography["rivers"].items():
        width = 1.1 if name in ("Danube", "Donau") else 0.6
        for part in parts:
            ax.plot(*coords(part), color=WATER, lw=width, zorder=2)
    ax.plot(0, 0, marker="*", ms=15, mec="white", mew=0.8, mfc=STAR, zorder=7)


def scale_bar(ax, x, y, km):
    ax.plot(
        [x, x + km], [y, y], color=INK, lw=1.2, marker="|", ms=5, solid_capstyle="butt", zorder=6
    )
    place(ax, (x + km / 2, y), f"{km} km", 0, 8, "center", INK, fontsize=8.5)


def distance(xy):
    return f"{np.linalg.norm(xy):.0f} km"


def stations(words, sites, geography):
    """Figure 1 reduced to the stations named on the page: near Barič, then the region."""
    region_bounds = (-300, 580, -200, 440)
    panels = [(LOCAL, False), (region_bounds, True)]
    aspect = [(x1 - x0) / (y1 - y0) for (x0, x1, y0, y1), _ in panels]
    margin, gap = 0.02, 0.12  # inches
    height = (WIDTH - 2 * margin - gap) / sum(aspect)
    fig = plt.figure(figsize=(WIDTH, height + 2 * margin))
    w, h = fig.get_size_inches()
    left = margin
    axes = []
    for ratio, (bounds, sea) in zip(aspect, panels):
        ax = fig.add_axes([left / w, margin / h, ratio * height / w, height / h])
        basemap(ax, bounds, geography, sea)
        axes.append(ax)
        left += ratio * height + gap
    near, region = axes

    near.plot(*BELGRADE, "s", color=INK, ms=5, mec="white", mew=0.6, zorder=6)
    place(near, BELGRADE, words["belgrade"], 6, 5, "left", INK)
    place(near, (0, 0), "Barič", -9, 2, "right", STAR, weight="bold")
    for code, name, dx, dy, ha in [
        ("AVAS", "Avala", 7, -7, "left"),
        ("DIVS", "Divčibare", 0, -12, "center"),
    ]:
        near.plot(*sites[code], "o", ms=7, mfc=GROUND, mec="white", mew=0.8, zorder=6)
        place(near, sites[code], f"{name} · {distance(sites[code])}", dx, dy, ha, GROUND)
    place(
        near, (-75, 62), words["danube"], 0, 0, "center", "#4582a3", fontsize=8.5,
        fontstyle="italic", rotation=-18,
    )
    scale_bar(near, 45, -97, 50)

    x0, x1, y0, y1 = LOCAL
    outline = plt.Rectangle((x0, y0), x1 - x0, y1 - y0, ec=GROUND, fc="none", lw=0.8, zorder=4)
    region.add_patch(outline)
    for name, (x, y) in words["countries"].items():
        region.text(x, y, name, ha="center", va="center", color="#68797b", fontsize=7.2, zorder=3)
    for code, name, dx, dy, ha in [
        ("IZH", "Gura Zlata", 7, -4, "left"),
        ("IBH", "Bucovina", -8, 0, "right"),
        ("IPH", "Ploștina", -8, 4, "right"),
    ]:
        x, y = sites[code]
        x0, x1, y0, y1 = region_bounds
        assert x0 < x < x1 and y0 < y < y1, code
        region.plot(x, y, "^", ms=8, mfc=AIR, mec="white", mew=0.8, zorder=6)
        place(
            region, (x, y), f"{name}\n{distance((x, y))}", dx, dy, ha, AIR, linespacing=1.1,
            multialignment=ha,
        )
    scale_bar(region, -280, -170, 200)
    return fig


def marker(ax, xy, event, size=8, *, hollow=False):
    """Hollow marks A's tentative position on the map and B′ on the timeline."""
    shape = {"D": "s", "B′": "D"}.get(event, "o")
    ax.plot(
        *xy, shape, ms=size * (0.85 if shape == "D" else 1),
        mfc="white" if hollow else COLOUR[event], mec=COLOUR[event] if hollow else "white",
        mew=1.5 if hollow else 0.8, zorder=5, clip_on=False,
    )


def positions(words):
    """Figure 3d: approximate positions relative to B, in meters with a 100 m grid."""
    points, _, _ = inputs()
    fig, plan = plt.subplots(figsize=(WIDTH, 2.15), layout="constrained")
    plan.set(xlim=(-700, 260), ylim=(-170, 170), aspect="equal", xticks=[], yticks=[])
    for side in plan.spines.values():
        side.set_color(GRID)
    for east in range(-600, 201, 100):
        plan.axvline(east, color=GRID, lw=0.5, zorder=0)
    for north in range(-100, 101, 100):
        plan.axhline(north, color=GRID, lw=0.5, zorder=0)
    west = (points["C"][0] + points["D"][0]) / 2  # Mean westward offset of C and D.
    plan.plot([west, west, 0, 0], [-90, -100, -100, -90], color=SLATE, lw=0.8)
    span = words["half_km"].format(km=number(-west / 1000, 1, words))
    plan.text(west / 2, -112, span, ha="center", va="top", color=SLATE)
    for event, (dx, dy, ha) in {
        "A": (-9, 2, "right"),
        "B": (9, -2, "left"),
        "C": (-9, 0, "right"),
        "D": (9, -2, "left"),
        "E": (9, 0, "left"),
    }.items():
        marker(plan, points[event], event, hollow=event == "A")
        place(plan, points[event], event, dx, dy, ha, COLOUR[event], weight="bold", fontsize=10.5)
    plan.text(-690, 150, "← " + words["west"], va="top", color=SLATE)
    plan.text(250, 150, words["east"] + " →", va="top", ha="right", color=SLATE)
    arrow = dict(arrowstyle="-|>", color=SLATE, lw=0.9)
    plan.annotate("", (215, -60), (215, -150), arrowprops=arrow)
    plan.text(215, -52, words["north"], ha="center", va="bottom", color=SLATE)
    return fig


def timeline(words):
    """Figure 3f: one lane per group. B′ is drawn with the eastern group, near B."""
    _, origins, _ = inputs()
    clock = {event: float(t) for event, t in origins.items()}
    fig, lanes = plt.subplots(figsize=(WIDTH, 1.45), layout="constrained")
    start = clock["A"] - 60
    lanes.set(xlim=(start, clock["E"] + 60), ylim=(-0.6, 1.75))
    bare(lanes)
    for y, name in [(1, words["east"]), (0, words["west"])]:
        lanes.axhline(y, color=GRID, lw=1.2, zorder=0)
        lanes.text(start - 15, y, name, ha="right", va="center", color=INK)
    for event in EVENTS:
        y = 0 if event in ("C", "D") else 1
        marker(lanes, (clock[event], y), event, 7.5, hollow=event == "B′")
        dx = {"B": -7.2, "B′": 7.2}.get(event, 0)  # Separate the labels of B and B′.
        place(lanes, (clock[event], y), event, dx, 12, "center", COLOUR[event], weight="bold",
              fontsize=10)
    clock_ticks(lanes, "03:38:00", clock["E"] + 60)
    lanes.set_xlabel(words["local_time"], color=SLATE)
    return fig


@mpl.rc_context(STYLE)
def main():
    sites = load_sites()
    geography = json.loads(GEOGRAPHY.read_text(encoding="utf8"))
    for language, words in LABELS.items():
        save(two_waves(words), "waves", language)
        save(avala(words), "avala", language)
        save_preview(words, language)
        save(stations(words, sites, geography), "stations", language)
        save(positions(words), "positions", language)
        save(timeline(words), "timeline", language)
    save_viewer_preview()
    print(f"Wrote illustrations and link previews to {IMG.relative_to(ROOT)}.")


if __name__ == "__main__":
    main()
