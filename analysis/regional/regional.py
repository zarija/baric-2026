"""First-arrival lags at 24 stations for relative location (Section S3) and amplitude (Section S5).

The search is conditional on five candidate intervals measured earlier. This
is a reanalysis of the same recordings, not an independent detection test.
All amplitude metrics refer to counts within one channel. Model coordinates
are relative to B. The position used for the bearings is a reference only.

regional_channels.csv contains measurements per component and frequency band.
regional_stations.csv records the band medians and exclusions at each station.
regional_fits.csv gives the fitted locations and single-station omissions.
regional_sensitivity.csv separates changes in timing from changes in station set.
regional_precision.csv repeats the selection and fits without rounding the
correlation and lag to the precision used in the manuscript.
"""

import csv
from collections import defaultdict
from hashlib import sha256
from math import atan2, degrees

import airwave_comparison
import numpy as np
from followup_records import (
    EVENT,
    complete,
    covers_event,
    records,
    saved_digests,
    station_xml,
)

from site_geometry import geometry
from study_inputs import B_AFTER_T0, DIVS_LAGS, REGIONAL_REPEAT, ROOT
from wave_signals import butter_bandpass
from wave_signals import rms as trace_rms

FIRST = ROOT / "data/seismic"
NEXT = ROOT / "data/additional"
FILES = {
    FIRST: (
        "CR.MK13 CR.MK18 CR.MK25 CR.MK32 CR.MK40 CR.MK45 CR.MK47 "
        "CR.MK50 CR.MK59 CR.MK61 CR.MK62 GE.PSZ MN.BLY MN.PDG"
    ).split(),
    NEXT: (
        "CR.CR21 CR.CR34 CR.MK05 CR.MK17 CR.MK58 HU.AMBH HU.MORH "
        "RO.MDVR RO.TIM MN.DIVS.ItalyOrEIDA.HH"
    ).split(),
}
# Search centers in seconds. B is measured from 02:10 UTC. A, C, D, E use
# the DIVS lags in Table S1, and Bprime uses the initial regional peak in Section S2.
B = B_AFTER_T0
LAGS = {
    event: REGIONAL_REPEAT if event == "Bprime" else DIVS_LAGS[event]
    for event in ("A", "Bprime", "C", "D", "E")
}
BANDS = ((1, 5), (2, 8), (3, 10), (5, 13))
# Retrospective possible cycle skips. Repeat without any manual exclusions.
EXCLUDE = {"A": {"MN.BLY", "CR.CR34"}, "Bprime": {"MN.BLY", "CR.MK13"}, "D": {"CR.MK50"}}
SELECTIONS = dict(nominal=0.30, all30=0.30, all40=0.40, all50=0.50, all60=0.60)


def save(name, fields, data):
    path = ROOT / "results" / ("regional_" + name + ".csv")
    path.parent.mkdir(exist_ok=True)
    with path.open("w", encoding="utf8", newline="") as out:
        writer = csv.DictWriter(out, fields.split(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)


def read(path, site):
    raw = path.with_suffix(".xml").read_bytes()
    doc = station_xml(raw, "Unrecognized StationXML")
    net, sta = site.split(".")
    (node,) = doc.findall(f"./{{*}}Network[@code='{net}']/{{*}}Station[@code='{sta}']")
    lat, lon = (float(node.findtext("{*}" + key)) for key in ("Latitude", "Longitude"))
    km, bearing = geometry(lat, lon)
    rates = {}
    for ch in node.findall("{*}Channel"):
        if not covers_event(ch):
            continue
        sid = ".".join((site, ch.get("locationCode", ""), ch.get("code")))
        rates[sid] = 0 if sid in rates else float(ch.findtext("{*}SampleRate"))
    traces = complete(records(path, EVENT), rates, 22 * 60, 63 * 60)
    for family in ("HH", "SH", "HN", "EH"):
        chosen = {s: v for s, v in traces.items() if s.split(".")[-1][:2] == family}
        if len(chosen) in (1, 3) and sum(s.endswith("Z") for s in chosen) == 1:
            return lat, lon, km, bearing, chosen
    raise ValueError("Missing complete vertical record at " + site)


def filtered(x, rate, lo, hi):
    return butter_bandpass(x - x.mean(), rate, lo, hi)


def rms(x):
    return trace_rms(x, axis=None)


def pick(km, channels):
    """First quarter-second RMS above five times the preceding baseline median."""
    start, rate, x = next(v for s, v in channels.items() if s.endswith("Z"))
    y = filtered(x, rate, 2, 10)
    times = min(km / 6, km / 8 + 6.8) - 10 + np.arange(80) * 0.25
    env = [rms(y[int((B + t - start) * rate) : int((B + t + 0.25 - start) * rate)]) for t in times]
    above = np.flatnonzero(env > 5 * np.median(env[:12]))
    return times[above[0]] if len(above) else None


def align(y, rate, i, n, centre):
    """Native-rate Pearson scan and a three-point parabolic interpolation."""
    a = y[i : i + n]
    a = a - a.mean()
    half = round(0.6 * rate)
    k = round(centre * rate) - half
    b = y[i + k : i + k + n + 2 * half]
    ones = np.ones(n)
    power = np.correlate(b * b, ones, "valid") - np.correlate(b, ones, "valid") ** 2 / n
    if np.min(power) <= 0 or a @ a <= 0:
        raise ValueError("Undefined waveform correlation")
    cc = np.correlate(b, a, "valid") / np.sqrt((a @ a) * power)
    j = int(np.argmax(cc))
    offset, peak = 0.0, cc[j]
    if 0 < j < len(cc) - 1:
        left, center, right = cc[j - 1 : j + 2]
        curvature = left - 2 * center + right
        if curvature:
            offset = 0.5 * (left - right) / curvature
            peak = center - 0.25 * (left - right) * offset
    return (k + j + offset) / rate, peak


def measure(variants):
    """Measure component lags near the fixed centers for each window and band."""
    sites, rows = {}, {name: [] for name, _, _ in variants}
    for folder, stems in FILES.items():
        digests = saved_digests(folder)
        for stem in stems:
            site = ".".join(stem.split(".")[:2])
            path = folder / (stem + ".mseed")
            for file in (path, path.with_suffix(".xml")):
                if sha256(file.read_bytes()).hexdigest() != digests[file.name]:
                    raise ValueError("Archive mismatch at " + file.name)
            lat, lon, km, bearing, channels = read(path, site)
            onset = pick(km, channels)
            sites[site] = dict(lat=lat, lon=lon, km=round(km, 2), bearing_deg=round(bearing, 2))
            if onset is None:
                print("No onset", site)
                continue
            for sid, (start, rate, data) in sorted(channels.items()):
                # Lag windows use the nearest sample. To retain the original
                # amplitude comparison, its windows start at the preceding sample.
                noise = int((B - 60 - start) * rate)
                for lo, hi in BANDS:
                    y = filtered(data, rate, lo, hi)
                    for name, dur, lead in variants:
                        sample = (B + (onset - lead) - start) * rate
                        n = round(dur * rate)
                        if name == "base":
                            i = int(sample)
                            a = y[i : i + n]
                            snr = rms(a) / rms(y[noise : noise + round(30 * rate)])
                        for event, centre in LAGS.items():
                            lag, r = align(y, rate, round(sample), n, centre)
                            row = dict(event=event, site=site, low_Hz=lo, lag_s=lag, r=r)
                            # Only the reference window supplies amplitudes to Section S5.
                            if name == "base":
                                j = i + round(lag * rate)
                                b = y[j : j + n]
                                row.update(
                                    channel=sid,
                                    high_Hz=hi,
                                    rate_Hz=rate,
                                    onset_s=round(onset, 6),
                                    snr_win=round(snr, 1),
                                    scale=round((a @ b) / (a @ a), 4),
                                    rms_ratio=round(rms(b) / rms(a), 4),
                                )
                            rows[name].append(row)
    return sites, rows


def station_lags(sites, rows, selection, threshold):
    """Combine components within bands, retaining three or more consistent bands."""
    channels = defaultdict(list)
    active = set()
    for r in rows:
        active.add(r["site"])
        if r["r"] >= threshold:
            channels[r["event"], r["site"], r["low_Hz"]].append(r["lag_s"])
    data = {}
    for event in LAGS:
        for site, geo in sites.items():
            medians = np.array(
                [np.median(v) for lo, _ in BANDS if (v := channels.get((event, site, lo)))]
            )
            keep = medians[abs(medians - np.median(medians)) <= 0.020] if len(medians) else medians
            lag, reason = "", ""
            if site not in active:
                reason = "no onset"
            elif len(medians) < 3:
                reason = "insufficient correlation"
            elif len(keep) < 3:
                reason = "inconsistent bands"
            else:
                lag = float(np.median(keep))
                if selection == "nominal" and site in EXCLUDE.get(event, ()):
                    reason = "possible cycle skip"
            data[event, site] = dict(
                event=event,
                site=site,
                **geo,
                selection=selection,
                bands=len(keep),
                lag_s=lag,
                included=int(not reason),
                residual_ms="",
                reason=reason,
            )
    # Direct difference of two station medians, not a separate waveform match.
    for site, geo in sites.items():
        c, d = data["C", site], data["D", site]
        ok = c["included"] and d["included"]
        data["D-C", site] = dict(
            event="D-C",
            site=site,
            **geo,
            selection=selection,
            bands="",
            lag_s=d["lag_s"] - c["lag_s"] if ok else "",
            included=ok,
            residual_ms="",
            reason="" if ok else "requires C and D",
        )
    return data


def prediction_check(design, lags):
    """Predict each selected station in turn, conditional on the existing lag picks."""
    # Each training fit needs four stations, including one residual degree of freedom.
    if len(lags) < 5:
        return {}
    same = np.empty_like(lags)
    free = np.empty_like(lags)
    for i in range(len(lags)):
        train = np.arange(len(lags)) != i
        params, _, rank, _ = np.linalg.lstsq(design[train], lags[train], rcond=None)
        if rank != 3:
            return {}
        # For a common source position the only unknown is the signed origin interval.
        same[i] = lags[i] - lags[train].mean()
        free[i] = lags[i] - design[i] @ params
    return dict(
        loo_same_ms=round(1000 * rms(same), 4),
        loo_free_ms=round(1000 * rms(free), 4),
        loo_improved=int(np.count_nonzero(np.abs(free) < np.abs(same))),
    )


def design_matrix(station_rows, vg=6.0, vn=8.0):
    """Intercept and east/north coefficients for a displacement measured in km."""
    slowness = np.array([1 / vg if r["km"] < 170 else 1 / vn for r in station_rows])
    az = np.deg2rad([r["bearing_deg"] for r in station_rows])
    return np.column_stack((np.ones_like(az), -slowness * np.sin(az), -slowness * np.cos(az)))


def fit(event, selection, variant, station_rows, vg=6.0, vn=8.0):
    out = dict(
        event=event,
        selection=selection,
        variant=variant,
        n=len(station_rows),
        sites=" ".join(row["site"] for row in station_rows),
    )
    # Require a residual degree of freedom beyond the three free parameters.
    if len(station_rows) < 4:
        return out
    design = design_matrix(station_rows, vg, vn)
    lags = np.array([r["lag_s"] for r in station_rows])
    params, _, rank, _ = np.linalg.lstsq(design, lags, rcond=None)
    if rank != 3:
        return out
    residual_ms = (lags - design @ params) * 1000
    if variant == "base":
        for row, res in zip(station_rows, residual_ms):
            row["residual_ms"] = round(res, 4)
    t, x, y = params
    out.update(
        dt_s=round(t, 7),
        east_m=round(x * 1000, 3),
        north_m=round(y * 1000, 3),
        distance_m=round(np.hypot(x, y) * 1000, 3),
        bearing_deg=round(degrees(atan2(x, y)) % 360, 3),
        rms_ms=round(rms(residual_ms), 4),
    )
    if not variant.startswith("omit_"):
        out.update(prediction_check(design, lags))
    return out


def matched_fits(result, reference, changed):
    """Remove lost sites, remeasure the common sites, then add newly eligible sites.

    Use the same threshold and exclusions at both ends. Retain the lags so
    that each intermediate fit can be checked directly, including D minus C.
    """
    event, selection, variant = result["event"], result["selection"], result["variant"]
    common = {r["site"] for r in reference} & {r["site"] for r in changed}
    steps = [
        ("reference", reference),
        ("common_reference", [r for r in reference if r["site"] in common]),
        ("common_variant", [r for r in changed if r["site"] in common]),
        ("variant", changed),
    ]
    # Conditional leverage of the only eastern station in the reference C fit.
    if (event, selection, variant) == ("C", "nominal", "drop_2_8"):
        steps.append(
            (
                "restore_MDVR",
                [r for r in reference if r["site"] in common or r["site"] == "RO.MDVR"],
            )
        )
    for stage, rows in steps:
        out = result.copy() if stage == "variant" else fit(event, selection, variant, rows)
        out["stage"] = stage
        out["lags_s"] = " ".join(f"{r['lag_s']:.7f}" for r in rows)
        if "dt_s" in out:
            # Geometry alone: the covariance per unit independent lag variance.
            # km/s and m/ms have the same numerical value.
            g = design_matrix(rows)
            q = np.linalg.inv(g.T @ g)
            out["rho_time_east"] = round(q[0, 1] / np.sqrt(q[0, 0] * q[1, 1]), 6)
            out["east_m_per_ms"] = round(np.sqrt(q[1, 1]), 6)
        yield out


def station_sets(sites, measurements):
    """Apply the same three-band rule to the reference and each sensitivity test."""
    tests = [("base", measurements["base"])]
    for low, high in BANDS:
        subset = [row for row in measurements["base"] if row["low_Hz"] != low]
        tests.append((f"drop_{low}_{high}", subset))
    tests.extend((name, rows) for name, rows in measurements.items() if name != "base")
    for variant, rows in tests:
        selections = SELECTIONS if variant == "base" else ("nominal", "all40", "all50")
        for selection in selections:
            data = station_lags(sites, rows, selection, SELECTIONS[selection])
            for event in (*LAGS, "D-C"):
                yield (event, selection, variant), [data[event, site] for site in sites]


def precision_change(paper, full):
    """Compare receiver sets and the east/north position, including unfittable cases."""
    old_sites = set(paper["sites"].split())
    new_sites = set(full["sites"].split())
    row = dict(
        event=paper["event"],
        selection=paper["selection"],
        variant=paper["variant"],
        paper_n=paper["n"],
        full_n=full["n"],
        paper_distance_m=paper.get("distance_m", ""),
        full_distance_m=full.get("distance_m", ""),
        removed_sites=" ".join(sorted(old_sites - new_sites)),
        added_sites=" ".join(sorted(new_sites - old_sites)),
    )
    if "distance_m" in paper and "distance_m" in full:
        row["shift_m"] = round(
            np.hypot(full["east_m"] - paper["east_m"], full["north_m"] - paper["north_m"]), 3
        )
    return row


def main():
    # Duration and lead time before the picked onset are in seconds.
    variants = [
        ("base", 5, 0.5),
        ("short", 2.5, 0.5),
        ("long", 8, 0.5),
        ("early", 5, 1.0),
        ("onset", 5, 0.0),
    ]
    sites, measurements = measure(variants)

    # The manuscript applied its correlation and 20 ms consistency criteria
    # to the recorded channel values (r to 0.001 and lag to 0.1 ms). Preserve
    # that convention for its tables and compare each fit to full precision.
    paper = {
        name: [dict(row, lag_s=round(row["lag_s"], 4), r=round(row["r"], 3)) for row in rows]
        for name, rows in measurements.items()
    }
    save(
        "channels",
        "event site channel low_Hz high_Hz rate_Hz onset_s lag_s r snr_win scale rms_ratio",
        paper["base"],
    )
    full = {
        key: fit(*key, [r for r in rows if r["included"]])
        for key, rows in station_sets(sites, measurements)
    }
    results, stations, matched, comparisons, constant_speed = [], [], [], [], []
    reference = {}
    for key, rows in station_sets(sites, paper):
        event, selection, variant = key
        used = [r for r in rows if r["included"]]
        result = fit(*key, used)
        comparisons.append(precision_change(result, full[key]))
        if variant != "base":
            matched.extend(matched_fits(result, reference[event, selection], used))
            if event != "D-C":
                results.append(result)
            continue

        reference[event, selection] = used
        stations.extend(rows)
        results.append(result)
        # Section S3 also uses 6 km/s at every distance, outside the six speed pairs.
        if selection == "nominal" and event in ("C", "D"):
            constant_speed.append(fit(event, selection, "constant_6", used, 6.0, 6.0))
        for vg in (5.8, 6.0, 6.3):
            for vn in (7.0, 8.0):
                if (vg, vn) != (6.0, 8.0):
                    results.append(fit(event, selection, f"speed_{vg:g}_{vn:g}", used, vg, vn))
        for i, row in enumerate(used):
            results.append(fit(event, selection, "omit_" + row["site"], used[:i] + used[i + 1 :]))

    for row in stations:
        if row["lag_s"] != "":
            row["lag_s"] = round(row["lag_s"], 7)
    save(
        "stations",
        "event site lat lon km bearing_deg selection bands lag_s included residual_ms reason",
        stations,
    )
    fields = (
        "event selection variant n dt_s east_m north_m distance_m bearing_deg rms_ms sites "
        "loo_same_ms loo_free_ms loo_improved"
    )
    save("sensitivity", fields + " stage lags_s rho_time_east east_m_per_ms", matched)
    save("fits", fields, results + constant_speed)
    save(
        "precision",
        "event selection variant paper_n full_n paper_distance_m full_distance_m "
        "shift_m removed_sites added_sites",
        comparisons,
    )
    airwave_comparison.compare()


if __name__ == "__main__":
    main()
