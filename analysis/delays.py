"""Delayed-signal checks on the frozen Barič recordings.

Section S1 uses chart peaks to check the airwave speed. Section S3 compares
within-station lags with the corresponding seismic lags at Divčibare.
"""

import numpy as np
from scipy import ndimage, signal

import derive
import mseed_local
import rsz
from result_tables import write_table
from site_geometry import REFERENCE, distance
from study_inputs import (
    REFERENCE_SPEED,
    SEARCH_CENTERS,
    SEISMIC_CONTROLS,
    T0,
    clock,
    read_csv,
    rsz_site,
    sec,
)
from wave_signals import channel, rectify, rms

ROWS = (158, 159, 160)
NOMINAL = (159, 31)
END_MASK = 30.0
DIVS_LATE = (193.0, 199.0)  # relative to source time, bin centers (s), upper exclusive


def write(name, names, values):
    write_table("delay_" + name, names, values, digits=7)


def bearing(origin, latlon):
    a, b, c, d = np.radians([*origin, *latlon])
    e = np.cos(c) * np.sin(d - b)
    n = np.cos(a) * np.sin(c) - np.sin(a) * np.cos(c) * np.cos(d - b)
    return np.degrees(np.arctan2(e, n)) % 360


def receiver_geometry():
    coords = {
        r["station"]: (float(r["lat"]), float(r["lon"])) for r in read_csv("data/rsz/stations.csv")
    }
    for key in ("IBH", "IZH", "IPH"):
        points = []
        for path in derive.inputs():
            if path.suffix == ".xml" and key in path.name:
                # Extract BDF channel coordinates from the same epoch as the data.
                (item,), _ = mseed_local.read_with_quality(path.with_suffix(".mseed"))
                ch = channel(path, item[0])
                points.append([float(ch.findtext(tag)) for tag in ("Latitude", "Longitude")])
        coords[key] = np.mean(points, axis=0)
    distances = {s: distance(*x) for s, x in coords.items()}
    bearings = {s: bearing(REFERENCE, x) for s, x in coords.items()}
    return distances, bearings


def peak_search(sets, widths, shifts):
    """Find the strongest joint peak over admissible chart columns."""
    r_max = ndimage.maximum_filter1d(sets, 3, axis=1)
    lo = rsz.LEFT + widths // 2 + 1
    hi = rsz.END - widths // 2 - 1
    x = np.arange(lo, hi - max(shifts))
    scores = np.minimum(np.minimum(sets[:, x], r_max[:, x + shifts[0]]), r_max[:, x + shifts[1]])
    best = scores.argmax(axis=1)
    return x[best], scores[np.arange(len(sets)), best]


def charts(raw, picks, dist, b_origin, paired, baseline, ground, offset):
    """Section S1. Locate delayed arrivals after masking expected direct arrivals."""
    names = list(raw)
    row, width = NOMINAL
    shifts = tuple(round(dt / rsz.STEP) for dt in paired)
    heights = {s: raw[s][row] for s in names}
    rsz.digital_check(heights["DIVS"], [picks[k]["MN.DIVS"] for k in "BE"], ground, offset)
    t = rsz.time(np.arange(len(heights["DIVS"])))
    dt = np.array(
        [
            [
                t - picks.get(k, {}).get(rsz_site(s), b_origin + target + dist[s] / REFERENCE_SPEED)
                for k, target in SEARCH_CENTERS.items()
            ]
            for s in names
        ]
    )
    original = np.array(
        [h / np.maximum(1, ndimage.median_filter(h, size=width)) for h in heights.values()]
    )
    choices, pixels, primary = [], [], []
    for length in (END_MASK, 40.0):
        bad = np.any((dt >= -4) & (dt <= length), axis=1)
        peaks, score = peak_search(np.where(bad, 0, original), width, shifts)
        for i, site in enumerate(names):
            x, val = peaks[i], score[i]
            ok = int(val >= rsz.CUT)
            delay = t[x] - b_origin if ok else ""
            choices.append((row, width, length, site, x, val, ok, delay))
            if length != END_MASK:
                continue
            primary.append((site, dist[site], x, val, ok, delay))
            if ok:
                for k in "CDE":
                    center = paired[0] if k == "D" else baseline[k]
                    j = rsz.peak(original[i], x + round(center / rsz.STEP))
                    h = heights[site]
                    pixels.append(
                        (
                            site,
                            k,
                            x,
                            j,
                            int(h[x] == row + 1),
                            int(h[j] == row + 1),
                            int(bad[i, j]),
                            baseline[k],
                        )
                    )
    rsz.table("chart_primary", "station distance_km column score included delay_s", primary)
    write("choices", "row width mask_after_s station column score selected delay_s", choices)
    write(
        "pixels",
        "station event B_column event_column B_at_image_edge event_at_image_edge "
        "in_prompt_mask ground_lag_s",
        pixels,
    )


def divs_peak_test(ground, off, b_origin, lags):
    """Common window for delayed peaks, ending before B's first arrival in A's row."""
    bins = rms(ground.reshape(-1, 40))
    times = T0 + off + np.arange(len(bins)) + 0.5
    early, late = SEISMIC_CONTROLS
    quiet = (times >= T0 + early[0]) & (times < T0 + early[1])
    both = quiet | ((times >= T0 + late[0]) & (times < T0 + late[1]))
    background = np.median(bins[quiet])
    print(
        f"DIVS: median {background:.2f} counts, maximum of {both.sum()} control bins "
        f"{bins[both].max():.2f} counts."
    )
    indices = {}
    for name, lag in lags.items():
        dt = times - b_origin - lag
        sel = np.flatnonzero((dt >= DIVS_LATE[0]) & (dt < DIVS_LATE[1]))
        indices[name] = j = sel[np.argmax(bins[sel])]
        print(
            name,
            clock(times[j]),
            round(dt[j], 2),
            round(bins[j], 2),
            round(bins[j] / background, 2),
        )

    # Test for backward leakage of B through the two-sided filter. Taper the last
    # half-second before 03:40:48 CET and zero all later raw samples, then refilter.
    raw, fs, offset = derive.divs_hour()
    if len(raw) != len(ground) or abs(offset - off) > 0.0001:
        raise ValueError("Check DIVS sample grid")
    y = raw.astype(float)
    end = int(np.ceil((sec("03:40:48") - T0 - off) * fs))
    y[end - 20 : end] *= 0.5 + 0.5 * np.cos(np.linspace(0, np.pi, 20))
    y[end:] = 0
    before = rms(rectify(y, 40, "ground").reshape(-1, 40))
    print(f"DIVS A candidate in truncated record: {before[indices['A']]:.2f} counts")
    return indices, bins, times, background


def digital_lags(records, picks, b_origin):
    """Measure within-receiver shifts. These are local lag searches, not detections."""
    arrays, ground, off = records
    b_pick = picks["B"]["MN.DIVS"]
    ground_start = b_pick - 0.5 - T0 - off
    baseline = {
        k: derive.compare(ground[None], 40, ground_start, 8, SEARCH_CENTERS[k], 4)[0]
        for k in "CDE"
    }
    rows, store = [], {}
    anchor = b_origin + 196
    envelope = np.abs(signal.hilbert(ground))
    centers = (("IZH", "03:51:53"), ("IBH", "04:08:12"), ("DIVS", clock(b_origin + 193)))
    for site, center in centers:
        if site == "DIVS":
            series = ndimage.uniform_filter1d(envelope, 10)[None]
            rate, start, width = 40, b_origin + 193 - T0 - off, 0.25
        else:
            series, rate, _ = arrays[site]
            start, width = sec(center) - T0 - 10, 0
        values = []
        for k in "CDE":
            lag, cc = derive.compare(series, rate, start, 20, baseline[k], 5)
            rows.append(
                (
                    site,
                    k,
                    "envelope" if width else "main",
                    center,
                    20,
                    width,
                    lag,
                    baseline[k],
                    lag - baseline[k],
                    cc,
                )
            )
            values.append(lag - baseline[k])
        store[site] = values
    write(
        "waveforms",
        "station event template B_center_or_envelope_start_CET "
        "duration_s smooth_s lag_s ground_lag_s difference_s mean_r",
        rows,
    )
    # 1 s RMS samples anchored to the first stored sample, like the main figures.
    packets = []
    lag_a = derive.compare(ground[None], 40, ground_start, 8, SEARCH_CENTERS["A"], 4)[0]
    indices, bins, times, background = divs_peak_test(
        ground, off, b_origin, {"A": lag_a, "B": 0.0, **baseline}
    )
    # A has no uncontaminated long delayed window for the amplitude ratio test.
    j = indices["A"]
    packets.append(
        (
            "A",
            "candidate",
            clock(times[j]),
            times[j] - b_origin - lag_a,
            bins[j],
            background,
            bins[j] / background,
        )
    )
    for k in "BCDE":
        base = baseline.get(k, 0.0)
        for kind, at in (("prompt", b_pick + base), ("delayed", anchor + base)):
            sel = np.flatnonzero((times >= at - 2) & (times < at + 10))
            j = sel[np.argmax(bins[sel])]
            if kind == "delayed" and j != indices[k]:
                raise ValueError("Check peak identity across the two DIVS windows")
            packets.append(
                (
                    k,
                    kind,
                    clock(times[j]),
                    times[j] - b_origin - base,
                    bins[j],
                    background,
                    bins[j] / background,
                )
            )
    write(
        "divs",
        "event packet peak_CET delay_from_B_plus_ground_lag_s "
        "peak_RMS_counts control_median_counts peak_to_control",
        packets,
    )
    return baseline, store


def main(records, picks, b_origin, deltas):
    dist, az = receiver_geometry()
    paired = [np.median(deltas[event]) for event in "DE"]
    baseline, digital = digital_lags(records, picks, b_origin)
    _, ground, offset = records
    charts(rsz.read_profiles(), picks, dist, b_origin, paired, baseline, ground, offset)
    offsets = []
    for site in ("IZH", "IBH", "DIVS"):
        c, lag_d, e = digital[site]
        offsets.append((site, az[site], c, lag_d, e if site != "IBH" else ""))
    write("offsets", "station bearing_deg C_s D_s E_s", offsets)
    write("bearings", "station bearing_deg", sorted(az.items()))
