"""Compute conditional blast yields for Table 1 and Sections S4–S5.

Run after the array, seismic and bulletin analyses. All times in the results
are in seconds, pressure in Pa, and yields in tons of TNT equivalent.
"""

from math import floor, log10
from statistics import mean, median

import numpy as np
import pressure
import relative
from output import save

# Sayarim, 26 August 2009. Gitterman (2010), Monitoring Research Review,
# pp. 708–719, Tables 2 and 4. Use the mean of site medians for periods.
IMPULSE_T = [101, 93, 95, 98, 92]
SAYARIM = {
    "MZDB": [2.52],
    "MMLB": [3.00],
    "IMA": [2.50, 2.57, 2.53, 2.50, 2.48],
    "Meron_GII": [2.53],
    "CYPR": [2.56, 2.71, 2.66],
}
REF_T = mean(median(x) for x in SAYARIM.values())
REF_YIELD = round(mean(IMPULSE_T))
POWER = 3.34


def estimate(period):
    return REF_YIELD * (period / REF_T) ** POWER


def absolute(periods):
    """Table S5 and the filter and single-array sensitivities in Section S4."""
    rows, baseline = [], []
    for method in ("response", "extended", "extended_positive"):
        # Only the positive-swing check at IBH differs from the extended passband run.
        band = "response" if method == "response" else "extended"
        ibh = periods["IBH", "B", "fixed", 40, method]
        iph = periods["IPH", "B", "fixed", 40, band]
        for packet, width in (("early", 20), ("late", 20), ("early", 10), ("omit", 0)):
            if packet == "omit" and method != "response":
                continue
            izh = periods["IZH", "B", packet, width, band] if width else None
            t = mean([izh, ibh, iph] if width else [ibh, iph])
            rows.append(
                dict(
                    method=method,
                    IZH_packet=packet,
                    IZH_width_s=width,
                    IZH_s=izh,
                    IBH_s=ibh,
                    IPH_s=iph,
                    mean_period_s=t,
                    W_S_t=estimate(t),
                    W_1_t=10**0.42 * t**POWER,
                    W_2_t=10**0.72 * t**POWER,
                    IZH_alone_t=estimate(izh) if width else "",
                    IBH_alone_t=estimate(ibh),
                    IPH_alone_t=estimate(iph),
                )
            )
            if method == "response" and width:
                baseline.append(estimate(t))
    save("pressure_comparisons", rows)
    return baseline


def summary(absolute_b, ratios, scenarios):
    """Combine unrounded yields for Table 1 and retain the sensitivity ranges."""
    rows = []
    for e in ("A", "B", "Bprime", "C", "D", "E"):
        q = [1.0] if e == "B" else [values[e] for values in ratios.values()]
        all_q = [1.0] if e == "B" else [r[f"W_{e}_B"] for r in scenarios]
        # Three pressure choices for B, six pressure × seismic combinations
        # for each other event. Report the median to one significant figure.
        central_t = median(b * ratio for b in absolute_b for ratio in q)
        precision = -1 if e == "B" else 0
        rows.append(
            dict(
                event=e,
                percent_B_min=round(100 * min(q)),
                percent_B_max=round(100 * max(q)),
                TNT_min_t=int(round(min(absolute_b) * min(q), precision)),
                TNT_max_t=int(round(max(absolute_b) * max(q), precision)),
                beta_range_percent_min=round(100 * min(all_q)),
                beta_range_percent_max=round(100 * max(all_q)),
                beta_range_min_t=int(round(min(absolute_b) * min(all_q), precision)),
                beta_range_max_t=int(round(max(absolute_b) * max(all_q), precision)),
                percent_B=round(100 * median(q)),
                TNT_t=int(round(central_t, -floor(log10(central_t)))),
            )
        )
    save("event_yields", rows)


def main():
    periods = pressure.main()
    estimates = absolute(periods)
    ratios, scenarios = relative.main()
    summary(estimates, ratios, scenarios)
    # Compare with the quoted results at the paper's reporting precision.
    assert [round(x) for x in estimates] == [235, 284, 324]
    shares = [r["B_fraction"] for r in scenarios if r["beta"] == relative.BETA]
    np.testing.assert_allclose(shares, [0.784, 0.721], atol=0.0005, rtol=0)
    print(f"Table S5 including IZH (t): {', '.join(str(round(x)) for x in estimates)}")
    print(f"B's share at beta = {relative.BETA:.5f}: {min(shares):.1%}–{max(shares):.1%}")
    early = periods["IZH", "D", "early", 20, "response"]
    late = periods["IZH", "D", "late", 20, "response"]
    predicted = [
        periods["IZH", "B", "late", 20, "response"] * r["W_D_B"] ** (1 / POWER) for r in scenarios
    ]
    print(
        f"D's two periods imply a {(late / early) ** POWER:.1f}-fold yield difference. "
        f"Expected late period from scaling: {min(predicted):.1f}–{max(predicted):.1f} s."
    )


if __name__ == "__main__":
    main()
