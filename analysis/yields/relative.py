"""Relative TNT equivalents conditional on common source coupling (Section S5)."""

from itertools import product
from math import ceil, log10
from statistics import median

import numpy as np
from output import save

import regional
from study_inputs import read_csv, table

EVENTS = ("A", "Bprime", "C", "D", "E")
# Spadeadam and Buncefield. Original weights (lb) from Booth (2009),
# British Geological Survey OR/09/062. Buncefield uses the infrasound estimate.
BETA = log10(112200 / 1210) / (2.2 - 0.6)


def absolute_magnitude_check():
    """Extrapolate the two calibration points for comparison only, outside Table 1."""
    intercept = log10(1210 * 0.00045359237) - BETA * 0.6
    (ml_b,) = [
        float(r["magnitude"])
        for r in read_csv("data/rsz/solutions.csv")
        if r["source"] == "RSZ processed"
        and r["type"] == "ML"
        and r["origin_utc"].startswith("02:40:")
    ]
    # The Toulouse limits are equivalent local magnitudes (Souriau et al., 2002).
    for site, magnitudes in [("B", [ml_b]), ("Toulouse", [3.2, 3.4])]:
        tons = [10 ** (intercept + BETA * m) for m in magnitudes]
        print(f"Two-point absolute relation for {site} (t):", [round(v) for v in tons])


def bulletin():
    """Compare the seismic waveform estimates with paired RSZ station magnitudes."""
    pairs = {
        (r["group"], r["station"]): float(r["B_minus_j_ML"])
        for r in table("station_pairs")
        if r["B_minus_j_ML"]
    }
    rows, ratios = [], {}
    for r in table("station_magnitudes"):
        if r["subset"] != "all":
            continue
        event = r["group"]
        values = [v for (e, s), v in pairs.items() if e == event]
        delta = median(values)
        assert len(values) == int(r["n"]) and abs(delta - float(r["median"])) < 1e-7
        ratios[event] = 10 ** (-delta * BETA)
        rows.append(
            dict(
                event=event,
                stations=len(values),
                ML_B_minus_X=delta,
                nominal_amp_X_B=10 ** (-delta),
                beta=BETA,
                W_X_B=ratios[event],
                sampling_low=10 ** (-float(r["bootstrap_97.5pct"]) * BETA),
                sampling_high=10 ** (-float(r["bootstrap_2.5pct"]) * BETA),
            )
        )
    save("relative_magnitudes", rows)
    common = {s for e, s in pairs if e == "D" and ("E", s) in pairs}
    higher = sum(pairs["D", s] < pairs["E", s] for s in common)
    print(f"D exceeds E in bulletin magnitude at {higher} of {len(common)} paired stations.")
    exclusions = []
    for omit in ((), ("RO.MDVR", "SJ.VRSS")):
        delta = [v for (e, s), v in pairs.items() if e == "D" and s not in omit]
        exclusions.append(
            dict(
                omit=" ".join(omit) or "none",
                stations=len(delta),
                median_B_minus_D_ML=median(delta),
                beta=BETA,
                W_D_B=10 ** (-median(delta) * BETA),
            )
        )
    save("relative_exclusions", exclusions)
    return pairs, ratios


def peak_rms(y, fs, start, lo, hi):
    """Maximum 1 s RMS and center time, in steps of 0.5 s."""
    n = round(fs)
    assert n == fs and n % 2 == 0
    i, j = (int((t - start) * fs) for t in (lo, hi))
    assert 0 <= i < j <= len(y)
    offsets = range(i, j - n + 1, n // 2)
    rms = [regional.rms(y[k : k + n]) for k in offsets]
    peak = np.argmax(rms)
    return rms[peak], start + (offsets[peak] + n / 2) / fs


def waveform_checks(band, keep, pairs):
    """B′ background and D/B peak ratios from the original regional seismograms."""
    ratios, delays = [], []
    d = regional.B + regional.LAGS["D"]
    sites = [r for r in table("chart_primary") if int(r["included"])]
    dist, times = np.array([(float(r["distance_km"]), float(r["delay_s"])) for r in sites]).T
    speed = round(1000 * (dist @ dist) / (dist @ times))  # m/s, as in Section S1
    (vrss,) = [float(r["distance_km"]) for r in sites if r["station"] == "VRSS"]
    print(f"Predicted B airwave at VRSS, {1000 * vrss / speed - regional.LAGS['D']:.1f} s after D.")
    for folder, stems in regional.FILES.items():
        for stem in stems:
            site = ".".join(stem.split(".")[:2])
            rows = [
                r
                for r in band
                if r["site"] == site
                and (r["channel"] in keep or (r["event"] == "D" and site in ("MN.DIVS", "RO.MDVR")))
            ]
            if not rows:
                continue
            _, _, km, _, channels = regional.read(folder / (stem + ".mseed"), site)
            onset = regional.pick(km, channels)
            for sid, (start, fs, x) in sorted(channels.items()):
                selected = [r for r in rows if r["channel"] == sid]
                if not selected:
                    continue
                i = int((regional.B + (onset - 0.5) - start) * fs)
                n = round(5 * fs)
                y = regional.filtered(x, fs, 3, 10)
                z = regional.filtered(x, fs, 1, 10)
                for row in selected:
                    event = row["event"]
                    j = i + round(float(row["lag_s"]) * fs)
                    rms = regional.rms(y[j : j + n]) / regional.rms(y[i : i + n])
                    assert abs(rms - float(row["rms_ratio"])) < 0.000051
                    delta = pairs.get((event, site))
                    ratios.append(
                        dict(
                            event=event,
                            site=site,
                            channel=sid,
                            matched=int(sid in keep),
                            lag_s=row["lag_s"],
                            nominal_ML_amp_X_B=10 ** (-delta) if delta is not None else "",
                            projection=row["scale"],
                            rms=row["rms_ratio"],
                            pre5_rms_over_event_rms=regional.rms(y[j - n : j])
                            / regional.rms(y[j : j + n]),
                            peak_1_10Hz_30s_X_B=max(abs(z[j : j + 6 * n]))
                            / max(abs(z[i : i + 6 * n])),
                        )
                    )
                if site == "RO.MDVR":
                    ref, _ = peak_rms(z, fs, start, regional.B, regional.B + 60)
                    for lo, hi in ((0, 60), (100, 140)):
                        peak, t = peak_rms(z, fs, start, d + lo, d + hi)
                        delays.append(
                            dict(
                                site=site,
                                channel=sid,
                                start_from_D_s=lo,
                                end_from_D_s=hi,
                                B_rms_counts=ref,
                                peak_rms_counts=peak,
                                ratio_to_B=peak / ref,
                                center_from_D_s=t - d,
                                airwave_from_D_s=1000 * km / speed - regional.LAGS["D"],
                            )
                        )
    assert len(delays) == 6 and sum(r["matched"] for r in ratios) == len(keep) * len(EVENTS)
    save("relative_channels", ratios)
    save("relative_delays", delays)


def aggregate(stations, ids):
    return {e: median(stations[s][e] for s in ids) for e in EVENTS}


def sampling(stations, metric):
    """Resample stations jointly across all events. Use inverse-ECDF quantiles."""
    draws = []
    for ids in product(stations, repeat=len(stations)):
        w = {e: q**BETA for e, q in aggregate(stations, ids).items()}
        draws.append(
            {**{f"W_{e}_B": w[e] for e in EVENTS}, "B_fraction": 1 / (1 + sum(w.values()))}
        )
    for name in draws[0]:
        ordered = sorted(d[name] for d in draws)
        lo, hi = [ordered[ceil(p * len(draws)) - 1] for p in (0.025, 0.975)]
        yield dict(
            metric=metric,
            beta=BETA,
            parameter=name,
            stations=len(stations),
            resamples=len(draws),
            p025=lo,
            p975=hi,
        )


def main():
    pairs, magnitudes = bulletin()
    rows = table("regional_channels")
    matched = {}
    for edges in regional.BANDS:
        band = [r for r in rows if (int(r["low_Hz"]), int(r["high_Hz"])) == edges]
        keep = set.intersection(
            *[
                {
                    r["channel"]
                    for r in band
                    if r["event"] == e and float(r["r"]) >= 0.5 and float(r["snr_win"]) >= 5
                }
                for e in EVENTS
            ]
        )
        n = len({r["site"] for r in band if r["channel"] in keep})
        print(f"{edges[0]}–{edges[1]} Hz  |  matched channels = {len(keep)}  |  stations = {n}")
        matched[edges] = (n, band, keep)
    edges = max(matched, key=lambda pair: matched[pair][0])
    _, band, keep = matched[edges]
    assert edges == (3, 10) and len(keep) == 7
    waveform_checks(band, keep, pairs)
    ratios, draws, scenarios = {}, [], []
    selected = [r for r in band if r["channel"] in keep]
    for metric, field in [("projection", "scale"), ("rms", "rms_ratio")]:
        # Retain the four-decimal component measurements used in the paper.
        components = {(r["event"], r["channel"]): float(r[field]) for r in selected}
        assert all(components["E", c] > components["D", c] for c in keep)
        stations = {
            s: {
                e: median(float(r[field]) for r in selected if r["site"] == s and r["event"] == e)
                for e in EVENTS
            }
            for s in sorted({r["site"] for r in selected})
        }
        assert len(stations) == 5
        q = aggregate(stations, stations)
        draws.extend(sampling(stations, metric))
        for beta in (BETA, 1.0, 1.5):
            w = {e: q[e] ** beta for e in EVENTS}
            total = 1 + sum(w.values())
            reduced = total - w["Bprime"]
            if beta == BETA:
                ratios[metric] = w
            scenarios.append(
                dict(
                    metric=metric,
                    beta=beta,
                    **{f"amp_{e}_B": q[e] for e in EVENTS},
                    **{f"W_{e}_B": w[e] for e in EVENTS},
                    sequence_B=total,
                    B_fraction=1 / total,
                    without_Bprime_sequence_B=reduced,
                    without_Bprime_B_fraction=1 / reduced,
                    bulletin_D_B_fraction=1 / (total - w["D"] + magnitudes["D"])
                    if beta == BETA
                    else "",
                )
            )
    save("relative_scenarios", scenarios)
    save("relative_sampling", draws)
    absolute_magnitude_check()
    return ratios, scenarios
