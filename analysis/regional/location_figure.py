"""Relative positions, regional stations, P delays and an airwave timing check.

Figure 3 and Figure S2. All positions use the same assumed
factory reference. A centered, equal-distance projection preserves distances
and bearings from that point. Every receiver has weight one in the air fit.
"""

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from airwave_comparison import positions, unit

from plots.figure_style import save as save_figure
from plots.figure_style import stack, vector
from plots.sequence import sequence_page
from site_geometry import project
from study_inputs import ROOT, table

INK, BLUE, GREEN, RED = "#142f43", "#185586", "#007369", "#b34317"
SLATE, GRID = "#456071", "#d4e0e6"
STYLE = {
    "font.family": "DejaVu Sans",
    "font.size": 8.2,
    "text.color": INK,
    "axes.labelcolor": INK,
    "xtick.color": SLATE,
    "ytick.color": SLATE,
    "axes.edgecolor": "#9cb4c1",
    "axes.linewidth": 0.55,
    "lines.solid_capstyle": "round",
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "pdf.fonttype": 42,
}


def draw_geography(ax):
    """Natural Earth boundaries and a city marker, for orientation only."""
    lon, lat, disputed = np.loadtxt(
        ROOT / "data/geography" / "regional_borders.csv", delimiter=",", unpack=True
    )
    xy = project(lon, lat)
    for flag, style in [(0, "-"), (1, (0, (2, 1.5)))]:
        line = np.where(disputed == flag, xy, np.nan)
        ax.plot(*line, color="#94a8af", lw=0.6, ls=style, zorder=1)
    # Knez Mihailova Street, City of Belgrade
    # https://www.beograd.rs/en/discover-belgrade/a2015/Facts-about-Belgrade.html
    city = project(20 + 27 / 60 + 44 / 3600, 44 + 49 / 60 + 14 / 3600)
    ax.plot(*city, "s", color=INK, ms=3.6, mec="white", mew=0.5, zorder=5)
    ax.annotate(
        "Belgrade",
        city,
        (0, 5),
        textcoords="offset points",
        va="bottom",
        ha="center",
        size=7.3,
        color=INK,
    )


@matplotlib.rc_context(STYLE)
def draw_positions():
    """Keep the two map axes at the same scale, with B fixed at the origin."""
    records = [r for r in table("regional_fits") if r["selection"] == "nominal"]
    fig, ax = plt.subplots(figsize=(6.50, 2.65))
    fig.subplots_adjust(left=0.102, right=0.986, bottom=0.18, top=0.975)
    ax.set(
        xlim=(-680, 220),
        ylim=(-163, 167),
        aspect="equal",
        xticks=np.arange(-600, 201, 100),
        yticks=[-100, 0, 100],
        xlabel="East of B (m)",
        ylabel="North of B (m)",
    )
    ax.set_axisbelow(True)
    ax.grid(color=GRID, lw=0.5)
    ax.tick_params(length=2.5, pad=2)
    ax.axhline(0, color="#8ea8b8", lw=0.8)
    ax.axvline(0, color="#8ea8b8", lw=0.8)
    # Marker shapes and colors for C and D follow the seismic lag plot.
    styles = {
        "A": ("#225882", "o", -10, 11),
        "B": ("#6843A0", "o", 9, -9),
        "C": (GREEN, "o", -10, 11),
        "D": (RED, "s", 13, -11),
        "E": ("#225882", "o", 9, 7),
    }
    for event, (colour, marker, dx, dy) in styles.items():
        x, y = 0.0, 0.0
        if event != "B":
            rows = [r for r in records if r["event"] == event]
            (fit,) = [r for r in rows if r["variant"] == "base"]
            x, y = float(fit["east_m"]), float(fit["north_m"])
            omissions = [r for r in rows if r["variant"].startswith("omit_")]
            assert len(omissions) == int(fit["n"])
            for row in omissions:
                a, b = float(row["east_m"]), float(row["north_m"])
                ax.plot([x, a], [y, b], color=colour, lw=0.68, alpha=0.52, zorder=2)
                ax.plot(a, b, "o", color=colour, ms=3.1, mew=0, alpha=0.65, zorder=3)
            bands = [r for r in rows if r["variant"].startswith("drop_")]
            assert len(bands) == 4
            for row in bands:
                ax.plot(
                    float(row["east_m"]),
                    float(row["north_m"]),
                    "x",
                    ms=5.7,
                    mew=1.15,
                    color=colour,
                    zorder=3.5,
                )
                if event == "C" and row["variant"] in ("drop_2_8", "drop_3_10"):
                    label, offset, side = (
                        ("Omit 2–8 Hz", 8, "left")
                        if row["variant"] == "drop_2_8"
                        else ("Omit 3–10 Hz", -6, "right")
                    )
                    ax.annotate(
                        label,
                        (float(row["east_m"]), float(row["north_m"])),
                        (offset, 0),
                        textcoords="offset points",
                        ha=side,
                        va="center",
                        fontsize=7.5,
                        color=colour,
                        zorder=4,
                        bbox=dict(facecolor="white", edgecolor="none", pad=0.5),
                    )
        open_marker = event == "A"
        ax.plot(
            x,
            y,
            marker,
            ms=7.4,
            color=colour,
            mfc="white" if open_marker else colour,
            mec=colour if open_marker else "white",
            mew=1.35 if open_marker else 0.85,
            zorder=4,
        )
        ax.annotate(
            event,
            (x, y),
            (dx, dy),
            textcoords="offset points",
            ha="center",
            va="center",
            color=colour,
            weight="bold",
            size=10,
            zorder=5,
        )
    for mark, label, size in [("o", "Omit one station", 3.3), ("x", "Omit one band", 5.7)]:
        ax.plot([], [], mark, color=SLATE, ms=size, mew=1 if mark == "x" else 0, label=label)
    ax.legend(
        loc="upper left",
        ncol=2,
        frameon=False,
        borderaxespad=0.6,
        handlelength=1.0,
        handletextpad=0.35,
        columnspacing=1.3,
        fontsize=7.8,
    )
    save_figure(fig, "positions", creator="Barič analysis")


@matplotlib.rc_context(STYLE)
def draw():
    rows = [
        r for r in table("regional_stations") if r["selection"] == "nominal" and r["event"] in "CD"
    ]
    fits = {
        r["event"]: r
        for r in table("regional_fits")
        if r["selection"] == "nominal" and r["variant"] == "base"
    }
    xy = positions("nominal")
    obs = [
        r
        for r in table("airwave_check")
        if r["selection"] == "nominal" and r["speed_m_s"] == r["array_speed_m_s"] == "340"
    ]
    fig = plt.figure(figsize=(6.50, 3.43))
    geo = fig.add_axes([0.067, 0.139, 0.372, 0.776])
    top = fig.add_axes([0.56, 0.572, 0.426, 0.323])
    bot = fig.add_axes([0.56, 0.139, 0.426, 0.318])
    for ax in (geo, top, bot):
        ax.grid(color=GRID, lw=0.5)
        ax.tick_params(length=2.5, pad=2)
        ax.set_axisbelow(True)
    geo.set(
        aspect="equal",
        xlim=(-307, 269),
        ylim=(-292, 400),
        xticks=[-200, 0, 200],
        yticks=[-200, 0, 200, 400],
        xlabel="East of Barič (km)",
        ylabel="North of Barič (km)",
    )
    geo.set_title("(a)   Regional receivers", loc="left", fontweight="bold", size=8.9, pad=7)
    draw_geography(geo)
    sites = {r["site"].split(".")[1]: float(r["km"]) * unit(float(r["bearing_deg"])) for r in rows}
    used = {r["site"].split(".")[1] for r in rows if r["included"] == "1"}
    for r in table("array_geometry"):
        if r["site"] == "IZH":
            theta = round(
                next(
                    float(v["bearing_deg"])
                    for v in table("packet_offsets")
                    if v["station"] == "IZH"
                ),
                4,
            )
            sites["IZH"] = float(r["distance_km"]) * unit(theta)
    for s, pos in sites.items():
        if s == "IZH":
            geo.plot(*pos, "^", ms=6.5, color=GREEN, mew=0.5, mec="white")
        else:
            geo.plot(
                *pos,
                "o",
                ms=4.6,
                mew=0.55,
                mec="white" if s in used else "#9eafb8",
                mfc=BLUE if s in used else "white",
                zorder=4 if s in used else 3,
            )
    geo.plot(0, 0, "*", ms=10, mec="white", mew=0.4, color=RED, zorder=6)
    geo.text(13, -26, "Barič", size=8, ha="left", va="top", weight="bold", color=RED)
    for s, (dx, dy) in dict(
        PSZ=(6, -1),
        MDVR=(6, 4),
        MK62=(-1, -13),
        DIVS=(5, -5),
        BLY=(0, -13),
        PDG=(0, 10),
        IZH=(0, 10),
        AMBH=(0, 12),
        MORH=(-6, 13),
    ).items():
        arrow = (
            dict(arrowstyle="-", color=BLUE, lw=0.65, shrinkA=1, shrinkB=3, relpos=(0.78, 1))
            if s == "MK62"
            else None
        )
        geo.annotate(
            s,
            sites[s],
            (dx, dy),
            textcoords="offset points",
            arrowprops=arrow,
            ha="left" if dx > 0 else "right" if dx < 0 else "center",
            va="center",
            size=7.2,
            color=GREEN if s == "IZH" else BLUE,
            weight="bold" if s in ("MK62", "MDVR") else "normal",
        )
    for label in geo.texts:
        label.set_bbox(dict(facecolor="white", edgecolor="none", pad=0.5, alpha=0.85))
    for ax in (top, bot):
        ax.set(xticks=[0, 90, 180, 270, 360], xlim=(-6, 366))
        ax.axhline(0, color="#879eac", lw=0.72)
    top.set(ylim=(-855, 870), yticks=[-500, 0, 500], ylabel="Path change (m)")
    top.tick_params(labelbottom=False)
    top.set_title("(b)   Seismic arrivals", loc="left", fontweight="bold", size=8.9, pad=7)
    az = np.arange(361)
    points = {}
    for ev, col, mark in [("C", GREEN, "o"), ("D", RED, "s")]:
        group = [r for r in rows if r["event"] == ev and r["included"] == "1"]
        assert len(group) == int(fits[ev]["n"])
        x = [float(r["bearing_deg"]) for r in group]
        y = [
            (float(r["lag_s"]) - float(fits[ev]["dt_s"])) * (6000 if float(r["km"]) < 170 else 8000)
            for r in group
        ]
        top.plot(az, -xy[ev] @ unit(az), color=col, lw=1, ls="-" if ev == "C" else (0, (4, 2)))
        top.plot(x, y, mark, color=col, ms=4.6, mec="white", mew=0.4, label=ev)
        for row, bearing, shift in zip(group, x, y):
            points[ev, row["site"].split(".")[1]] = bearing, shift
    # Give the closely spaced PDG and DIVS measurements a shared annotation.
    for ev, site, text, offset, side, line in [
        ("D", "AMBH", "AMBH", (-3, 12), "left", False),
        ("C", "MDVR", "MDVR", (-3, 7.2), "center", False),
        ("C", "DIVS", "PDG, DIVS", (13, 17), "center", True),
        ("D", "MK62", "MK62", (3, 14.5), "center", True),
    ]:
        arrow = (
            dict(arrowstyle="-", color=SLATE, lw=0.55, shrinkA=0.6, shrinkB=3.3) if line else None
        )
        top.annotate(
            text,
            points[ev, site],
            offset,
            textcoords="offset points",
            ha=side,
            va="center",
            size=7.05,
            color=INK,
            arrowprops=arrow,
        )
    top.legend(
        ncol=2,
        loc="lower left",
        frameon=False,
        handlelength=0.9,
        handletextpad=0.22,
        columnspacing=0.9,
    )
    bot.set(
        ylabel="Excess lag (s)",
        ylim=(-2.1, 3.35),
        yticks=[-1, 0, 1, 2, 3],
        xlabel="Receiver bearing from Barič",
    )
    bot.set_xticklabels(["N", "E", "S", "W", "N"])
    bot.set_title("(c)   Airwave arrivals", loc="left", fontweight="bold", size=8.9, pad=4)
    b = float(obs[0]["common_s"])
    bot.plot(az, -(xy["C"] + xy["D"]) @ unit(az) / 680 + b, color=INK, lw=1.2)
    # At Trudelj only D enters the data and the model residual.
    offsets = {
        "VRSS": (-6, 6),
        "IBH": (-8, -10),
        "IZH": (8, -11),
        "AVAS": (8, 6),
        "TRUS": (7, 7),
        "DIVS": (5, 7),
        "TEKS": (0, 13),
    }
    for row in obs:
        s = row["site"]
        dx, dy = offsets[s]
        axx = float(row["bearing_deg"])
        v = float(row["recorded_s"])
        proj = float(row["projection_s"])
        if s == "TRUS":
            bot.plot(axx, proj + b, "+", color=INK, ms=6, mew=1.0)
        bot.plot(
            axx,
            v,
            "^" if s in ["IZH", "IBH"] else "o",
            ms=5.7,
            mec="white",
            mew=0.5,
            color=GREEN if s in ["IZH", "IBH"] else BLUE,
        )
        bot.annotate(
            s,
            (axx, v),
            (dx, dy),
            textcoords="offset points",
            ha="left" if dx > 0 else "right" if dx < 0 else "center",
            va="center",
            size=7.05,
        )
    return vector(fig)


if __name__ == "__main__":
    stack("locations", [draw(), sequence_page()], gap=10)
    draw_positions()
