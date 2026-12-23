"""Figure S3. Romanian pressure waveforms and the zero crossings used for periods."""

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
from scipy import signal

import arrays
from plots.figure_style import axes_style, save
from study_inputs import ROOT, table

INK = "#162F41"
BLUE = "#214F70"
TEAL = "#007568"
ORANGE = "#B1471D"
GREY = "#7892A3"


def picks():
    """CSV values are for verification only. The drawing uses measured crossings."""
    return {
        (r["site"], r["event"], r["packet"], int(r["width_s"])): r
        for r in table("yields/pressure_picks")
        if r["method"] == "response" and r["sensor"] == "beam" and r["shift_s"] == "0"
    }


def traces():
    """Use B's intersensor shifts on each corresponding arrival of B and D."""
    beams = {}
    for site, data, llh, hz, offset in arrays.read_inputs(ROOT / "analysis"):
        xy, _, _ = arrays.geometry(llh)
        edge = (0.8, 1, 5, 6) if site == "IZH" else (0.4, 0.5, 4, 5)
        filtered = arrays.band(data, hz, edge)
        band = signal.resample(filtered, arrays.SPAN * arrays.HZ, axis=-1)
        for event, kind, t in arrays.tested(site):
            if site != "IZH":
                if event != "B":
                    continue
                kind = "fixed"
            if event == "B":
                fit = arrays.fit(band, xy, np.array([t - offset]), 10 if site == "IZH" else 20)
                beams[site, kind] = arrays.beam(data, hz, xy, fit[0, arrays.SLOWNESS])
            if event in ("B", "D"):
                yield (site, event, kind), (beams[site, kind], hz, t - offset)
        if site == "IPH":
            break


def measure(series, width, row):
    """Half-open peak search, then linear interpolation at the bracketing zeros."""
    p, hz, centre = series
    i0 = round((centre - width / 2) * hz)
    k = i0 + np.argmax(abs(p[i0 : i0 + width * hz]))
    switches = np.flatnonzero(np.diff(np.signbit(p)))
    left, right = switches[switches < k][-1], switches[switches >= k][0]
    z = np.array([(j + p[j] / (p[j] - p[j + 1])) / hz - centre for j in (left, right)])
    period = 2 * (z[1] - z[0])
    result = (k / hz - centre, p[k], period)
    np.testing.assert_allclose(
        result, [float(row[i]) for i in ("peak_s", "signed_pa", "T_interp_s")], atol=1e-6, rtol=0
    )
    return (
        result,
        np.r_[z[0], np.arange(left + 1, right + 1) / hz - centre, z[1]],
        np.r_[0.0, p[left + 1 : right + 1], 0.0],
    )


def panel(ax, title, key, limits, marks, data, rows):
    series = data[key]
    p, hz, centre = series
    indices = round(centre * hz) + np.arange(-10 * hz, 10 * hz + 1)
    limit, tick = limits
    ax.set(
        xlim=(-10, 10), ylim=(-limit, limit), xticks=[-10, -5, 0, 5, 10], yticks=[-tick, 0, tick]
    )
    ax.grid(axis="x", color="#DFE7ED", lw=0.5)
    ax.axhline(0, lw=0.6, color=GREY)
    ax.plot(indices / hz - centre, p[indices], color=BLUE, lw=0.85, solid_capstyle="round")
    assert abs(p[indices]).max() < limit
    for width, label in marks:
        result, tx, ty = measure(series, width, rows[key + (width,)])
        peak, pascal, period = result
        assert -10 < tx[0] < tx[-1] < 10
        ax.fill_between(tx, 0, ty, color="#C0E6DF")
        ax.plot(tx, ty, color=TEAL, lw=1.45, solid_capstyle="round")
        ax.scatter(
            tx[[0, -1]], [0, 0], color=ORANGE, s=8, zorder=4, edgecolors="white", linewidths=0.4
        )
        ax.annotate(
            f"{period:.2f} s",
            (peak, pascal),
            xytext=label,
            ha="center",
            va="center",
            color=TEAL,
            weight="bold",
            fontsize=8,
            arrowprops=dict(arrowstyle="-", lw=0.65, color=TEAL, shrinkA=0, shrinkB=1.5),
        )
    ax.set_title(title, loc="left", weight="bold", fontsize=8.5, pad=4)


@matplotlib.rc_context()
def main():
    data = dict(traces())
    rows = picks()
    plt.rcParams.update(
        {
            **axes_style(INK, 8.5, GREY),
            "xtick.labelsize": 7.5,
            "ytick.labelsize": 7.5,
            "xtick.major.pad": 2.2,
            "ytick.major.pad": 2.2,
            "xtick.major.size": 2.2,
            "ytick.major.size": 2.2,
            "xtick.major.width": 0.55,
            "ytick.major.width": 0.55,
        }
    )
    fig, axes = plt.subplots(2, 3, figsize=(175 / 25.4, 84 / 25.4))
    fig.subplots_adjust(left=0.081, right=0.981, bottom=0.16, top=0.812, wspace=0.235, hspace=0.47)
    # Label the separation of the early and late window centers for each event.
    delay = {
        event: data["IZH", event, "late"][2] - data["IZH", event, "early"][2]
        for event in ("B", "D")
    }
    panels = [
        ("(a)  B, early", ("IZH", "B", "early"), (18, 15), [(10, (-4.4, -13)), (20, (3.4, 14))]),
        (f"(b)  B, late ({delay['B']:+.0f} s)", ("IZH", "B", "late"), (18, 15), [(20, (-5.1, 12))]),
        ("(e)  Bucovina  (504 km)", ("IBH", "B", "fixed"), (6, 5), [(40, (-5.9, 4.9))]),
        ("(c)  D, early", ("IZH", "D", "early"), (3.6, 3), [(20, (-4.5, -2.7))]),
        (
            f"(d)  D, late ({delay['D']:+.0f} s)",
            ("IZH", "D", "late"),
            (3.6, 3),
            [(20, (-5.1, 2.6))],
        ),
        ("(f)  Ploștina  (517 km)", ("IPH", "B", "fixed"), (2.4, 2), [(40, (-1.5, 1.66))]),
    ]
    for ax, args in zip(axes.flat, panels):
        panel(ax, *args, data, rows)
    for ax in axes[0]:
        ax.tick_params(labelbottom=False)
    for start, stop, title in [(0, 1, "Gura Zlata  (214 km)"), (2, 2, "B at greater distances")]:
        x = [axes[0, start].get_position().x0, axes[0, stop].get_position().x1]
        fig.text(sum(x) / 2, 0.955, title, ha="center", va="center", fontsize=9.1, weight="bold")
        fig.add_artist(
            plt.Line2D(x, [0.912, 0.912], transform=fig.transFigure, lw=0.65, color=GREY)
        )
    fig.text(0.013, 0.49, "Pressure (Pa)", ha="center", va="center", rotation=90)
    fig.text(
        0.53, 0.015, "Time from the center of each arrival window (s)", ha="center", va="bottom"
    )
    save(fig, "pulse-comparison", creator="Barič analysis")


if __name__ == "__main__":
    main()
