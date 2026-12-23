"""Figure 2. Display the measured peak pairs and the later pressure arrivals.

Keep each record on its own clock. Avala markers use the original chart columns,
Divčibare markers index one-second RMS bins, and Gura Zlata labels mark maxima
within 5 s of the late window centers. Only the pressure axis starts eleven
minutes later.
"""

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator

from arrays import tested
from avala import ROW
from derive import bins, divs_hour
from plots.figure_style import AMBER, BLUE, INK, PAPER_STYLE, SLATE, TEAL, stack, vector
from rsz import read_profiles, time as chart_seconds
from study_inputs import ROOT, T0, divs_pick, event_lags, sec, table
from wave_signals import read_observation, rectify


def avala_pairs():
    """Reuse the onset and peak selections from the half-hour chart search."""
    heights = read_profiles()["AVAS"][ROW]
    times = chart_seconds(np.arange(len(heights)))
    markers = {
        row["group"]: (times[int(row["rise_col"])], int(row["first_col"]), int(row["late_col"]))
        for row in table("avala_pairs")
    }
    return times, heights, markers


def divs_pairs():
    raw, rate, offset = divs_hour()
    counts = bins(rectify(raw, rate, "ground")[None, :], rate, 1)
    times = T0 + offset + np.arange(len(counts)) + 0.5
    markers = {
        row["event"]: (float(row["arrival_CET_s"]), int(row["first_bin"]), int(row["late_bin"]))
        for row in table("divs_pairs")
    }
    return times, counts, markers


def pressure_trace():
    """Take the median RMS over four response-corrected sensors on one clock."""
    traces = []
    clocks = set()
    for path in sorted((ROOT / "data/pressure").glob("CEEIN.RO.IZH*.mseed")):
        _, raw, rate, offset, channel, _ = read_observation(path, 6600, pressure=True)
        clocks.add((rate, offset))
        traces.append(rectify(raw, rate, "wide", channel))
    assert len(traces) == 4
    ((rate, offset),) = clocks
    pressure = bins(np.stack(traces), rate, 1)
    return T0 + offset + np.arange(len(pressure)) + 0.5, pressure


def plot_pairs(ax, times, values, picks, *, digital):
    """Bracket each pair from seismic onset to the delayed peak.

    Stagger the Divčibare brackets because C starts before B's delayed peak.
    The open marker identifies A's tentative airwave.
    """
    view = (times >= ax.get_xlim()[0] - 1) & (times <= ax.get_xlim()[1] + 1)
    ax.fill_between(times[view], ax.get_ylim()[0], values[view], step="mid", lw=0, color="#d9e4ec")
    ax.step(times[view], values[view], where="mid", color="#3b5971", lw=0.58)
    for e, (ref, i, j) in picks.items():
        late_time = times[j]
        top = 1.26 if digital and e == "C" else 1.08
        for x, lo, c in [
            (ref, 0, "#6843a0"),
            (
                late_time,
                ax.transAxes.inverted().transform(ax.transData.transform((late_time, values[j])))[
                    1
                ],
                TEAL,
            ),
        ]:
            ax.plot(
                [x, x],
                [lo, top],
                lw=0.7,
                color=c,
                ls=(0, (2, 2)),
                transform=ax.get_xaxis_transform(),
                clip_on=False,
            )
        ax.plot(
            [ref, late_time],
            [top, top],
            lw=0.7,
            color=SLATE,
            transform=ax.get_xaxis_transform(),
            clip_on=False,
        )
        xm = ref + (late_time - ref) * ({"B": 0.28, "D": 0.64}.get(e, 0.5) if digital else 0.5)
        label = f"{e}  {late_time - ref:.0f} s" if digital else f"{e}\n{late_time - ref:.0f} s"
        ax.text(
            xm,
            top + 0.035,
            label,
            weight="bold",
            fontsize=7.55,
            ha="center",
            va="bottom",
            transform=ax.get_xaxis_transform(),
        )
        ax.plot(times[i], values[i], "o", ms=5.2, mfc=BLUE, mec="white", mew=0.6, clip_on=False)
        weak = digital and e == "A"
        ax.plot(
            late_time,
            values[j],
            "v",
            ms=5.6,
            mfc="white" if weak else TEAL,
            mec=TEAL if weak else "white",
            mew=0.8 if weak else 0.5,
            zorder=4,
            clip_on=False,
        )


@mpl.rc_context(PAPER_STYLE)
def main():
    tp, p = pressure_trace()
    late = {e: T0 + s for e, branch, s in tested("IZH") if branch == "late"}
    height_pt = 466
    fig = plt.figure(figsize=(7.16, height_pt / 72))

    def axis(base, height, title, title_y, shift=0):
        ax = fig.add_axes([0.092, base / height_pt, 0.882, height / height_pt])
        ax.set_xlim(3 * 3600 + (36.2 + shift) * 60, 3 * 3600 + (55.8 + shift) * 60)
        ticks = (3 * 60 + shift + np.arange(37, 56, 2)) * 60
        ax.set_xticks(ticks, [f"{x // 3600:02d}:{x // 60 % 60:02d}" for x in ticks])
        ax.grid(axis="y", lw=0.45, color="#d9dfe3")
        fig.text(0.018, title_y / height_pt, title, va="center", fontsize=9.2, weight="bold")
        return ax

    av = axis(322, 100, "(a)   Avala · 20 km", 457)
    dv = axis(151, 100, "(b)   Divčibare · 66 km", 296)
    iz = axis(29, 87, "(c)   Gura Zlata (Romania) · 214 km", 129, 11)
    fig.legend(
        [Line2D([], [], color=c, ls="none", marker=m, ms=5) for c, m in [(BLUE, "o"), (TEAL, "v")]],
        ["Seismic peak", "Possible airwave peak"],
        ncol=2,
        loc="center right",
        fontsize=8,
        bbox_to_anchor=(0.985, 457 / height_pt),
        handlelength=1.1,
        handletextpad=0.4,
    )
    fig.text(
        0.974,
        296 / height_pt,
        "Open triangle indicates a tentative arrival",
        ha="right",
        va="center",
        color=SLATE,
    )
    av.set(ylim=(0, 166), yticks=[0, 40, 80, 120, 160], ylabel="Height (px)")
    av.axhline(160, color=SLATE, lw=0.62, ls=(0, (4, 2)))
    av.text(0.57, 1.033, "Chart clipping limit", transform=av.transAxes, color=SLATE, fontsize=7.6)
    dv.set(yscale="log", ylim=(18, 8000), ylabel="1 s RMS (counts)")
    dv.set_yticks([20, 100, 500, 2000, 6000], ["20", "100", "500", "2k", "6k"])
    dv.yaxis.set_minor_locator(NullLocator())
    plot_pairs(av, *avala_pairs(), digital=False)
    plot_pairs(dv, *divs_pairs(), digital=True)
    iz.set(yscale="log", ylim=(0.003, 120), ylabel="1 s RMS (Pa)", xlabel="Local time (CET)")
    iz.text(
        0.5,
        0.05,
        "Clock starts 11 min later",
        transform=iz.transAxes,
        ha="center",
        va="center",
        color=TEAL,
        weight="bold",
    )
    iz.set_yticks([0.01, 0.1, 1, 10], ["0.01", "0.1", "1", "10"])
    iz.yaxis.set_minor_locator(NullLocator())
    iz.plot(tp, p, lw=0.62, color=TEAL)
    for e, target in late.items():
        window = np.flatnonzero((tp >= target - 5) & (tp < target + 5))
        j = window[np.argmax(p[window])]
        iz.vlines(tp[j], 1.1 * p[j], 15, lw=0.6, color=INK)
        iz.text(tp[j], 31, e, ha="center", va="center", weight="bold", fontsize=8.4)
    # Apply the rounded regional lag to B's seismic picks and late pressure
    # window center. Offset only the Avala label to clear B's clipped airwave.
    avala_b = next(row for row in table("avala_pairs") if row["group"] == "B")
    lag = round(event_lags()["B′"])
    for ax, reference, dx in [
        (av, sec(avala_b["RSZ_pick_CET"]), -5),
        (dv, divs_pick(), 0),
        (iz, late["B"], 0),
    ]:
        prime = reference + lag
        ax.axvline(prime, ymin=0.015, ymax=0.80, ls=(0, (2.3, 1.9)), lw=0.95, color=AMBER, zorder=5)
        ax.annotate(
            "B′",
            (prime, 0.87),
            xycoords=ax.get_xaxis_transform(),
            xytext=(dx, 0),
            textcoords="offset points",
            ha="center",
            va="center",
            fontsize=8.4,
            weight="bold",
            color=AMBER,
            zorder=6,
            bbox=dict(facecolor="white", edgecolor="none", pad=0.25),
        )
    fig.align_ylabels([av, dv, iz])
    stack("chronology", [vector(fig)])


if __name__ == "__main__":
    main()
