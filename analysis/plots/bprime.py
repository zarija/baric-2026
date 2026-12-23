"""Figure S1. B′ search and normalized Divčibare waveforms."""

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullLocator

from plots.figure_style import (
    AMBER,
    BLUE,
    INK,
    LEFT,
    PAPER_STYLE,
    RIGHT,
    SLATE,
    TEAL,
    WIDTH,
    stack,
    vector,
)
from repeat_signals import divs, regional, segments
from study_inputs import EVENTS, event_lags


def matches(ax, result, lag, high, colour):
    time, r, background = result
    ax.axvspan(-16, 16, color="#e8eef1", zorder=1.1, lw=0)
    ax.set_ylim(-0.007, high)
    ax.set_yticks(np.arange(0, high, 0.2 if high > 0.5 else 0.1))
    ax.set_ylabel("Correlation", fontsize=7.6, labelpad=3)

    # Plot the maximum in each one-second bin, but label the fixed lag itself.
    x = np.arange(-240, 721)
    use = np.isfinite(r) & (np.abs(time) >= 16) & (time >= -240.5) & (time < 720.5)
    y = np.full(len(x), -np.inf)
    np.maximum.at(y, np.floor(time[use] + 0.5).astype(int) + 240, r[use])
    y[~np.isfinite(y)] = np.nan
    ax.plot(x, y, color=colour, lw=0.48)
    ax.axhline(background, ls=(0, (4, 3)), color=SLATE, lw=0.72)
    ax.text(
        582,
        background + 0.04 * high,
        f"Background max.  {background:.3f}",
        color=SLATE,
        fontsize=7.1,
        ha="right",
        bbox=dict(fc="white", ec="none", pad=0.45),
    )
    (j,) = np.flatnonzero(time == lag)
    ax.scatter(lag, r[j], color=AMBER, edgecolor="white", lw=0.65, s=27, zorder=4)
    ax.annotate(
        f"B′   {r[j]:.3f}",
        (lag, r[j]),
        xytext=(6, 0),
        textcoords="offset points",
        va="center",
        fontsize=8,
        weight="bold",
        color=AMBER,
        bbox=dict(fc="white", ec="none", pad=0.75),
    )


@mpl.rc_context(PAPER_STYLE)
def searches():
    amplitude, station = divs()
    network = regional()
    lags = event_lags()
    target = float(lags["B′"])
    tags = [(round(target) if e == "B′" else float(lags[e]), e) for e in EVENTS]
    # Preserve the existing full-width figure's aspect ratio in the article.
    fig, axes = plt.subplots(3, 1, figsize=(WIDTH, WIDTH * 4.22 / 8.1), sharex=True)
    fig.subplots_adjust(left=LEFT, right=RIGHT, top=0.931, bottom=0.151, hspace=0.49)
    titles = [
        "(a)   Divčibare, ground motion at 1–9 Hz",
        "(b)   Divčibare, correlation with B at 5–13 Hz",
        "(c)   Nine additional stations, mean correlation with B at 5–13 Hz",
    ]
    for ax, title in zip(axes, titles):
        ax.set_xlim(-240, 720)
        ax.set_title(title, loc="left", fontsize=7.6, weight="bold", pad=6)
        ax.grid(axis="y", lw=0.45, color="#d9dfe3")
        ax.grid(axis="x", lw=0.35, color="#e3e8eb")
        for pos, event in tags:
            ax.axvline(
                pos,
                color=AMBER if event == "B′" else "#b7c7d2",
                ls=(0, (2, 2)),
                lw=0.85 if event == "B′" else 0.67,
                zorder=1,
            )
    top = axes[0]
    top.set(yscale="log", ylim=(10, 32000))
    top.set_yticks([10, 100, 1000, 10000], ["10", "100", "1k", "10k"])
    top.yaxis.set_minor_locator(NullLocator())
    top.set_ylabel("1 s RMS (counts)", fontsize=7.6, labelpad=3)
    top.plot(*amplitude, color=BLUE, lw=0.48)
    for pos, event in tags:
        top.text(
            pos,
            0.99,
            event,
            ha="center",
            va="top",
            transform=top.get_xaxis_transform(),
            fontsize=8,
            color=AMBER if event == "B′" else INK,
            weight="bold",
            bbox=dict(fc="white", ec="none", pad=0.25),
        )
    matches(axes[1], station, 54.0, 0.83, BLUE)
    matches(axes[2], network, target, 0.35, TEAL)
    axes[-1].set_xticks(np.arange(-240, 721, 120))
    axes[-1].set_xlabel("Time relative to B at each station (s)")
    fig.align_ylabels(axes)
    return vector(fig)


@mpl.rc_context(PAPER_STYLE)
def comparison():
    """Use the traces and scaling from the same measurement as results/repeat.csv."""
    times, traces, scales, r = segments()
    fig, axes = plt.subplots(2, 1, figsize=(6.4, 135 / 72))
    fig.subplots_adjust(left=0.098, right=0.973, top=0.845, bottom=0.205, hspace=0.42)
    fig.text(0.098, 0.935, "(d)   Divčibare, normalized waveforms at 5–13 Hz", weight="bold")
    fig.text(
        0.975, 0.935, f"r = {r:.3f}     RMS(B′) / RMS(B) = {scales[1] / scales[0]:.3f}", ha="right"
    )
    for j, ax in enumerate(axes):
        ax.set(
            xlim=(8 * j, 8 * j + 8),
            ylim=(-4.6, 4.6),
            yticks=[-3, 0, 3],
            xticks=range(8 * j, 8 * j + 9),
        )
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=2, labelsize=7.1)
        ax.grid(lw=0.45, color="#dbe4ea")
        for k, (c, label) in enumerate([(BLUE, "B"), ("#c4590a", "B′  (+54 s)")]):
            ax.plot(times, traces[k], lw=0.64, color=c, label=label)
    axes[1].set_xlabel("Time from start of window (s)")
    fig.text(0.022, 0.52, "Standard deviations", rotation=90, va="center")
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="lower right",
        bbox_to_anchor=(0.995, -0.004),
        fontsize=7.2,
        handlelength=1.4,
        columnspacing=1.2,
        handletextpad=0.35,
        ncol=2,
        labelcolor="linecolor",
    )
    return vector(fig)


if __name__ == "__main__":
    stack("repeat", [searches(), comparison()])
