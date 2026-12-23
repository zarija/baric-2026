"""RSZ bulletin comparisons and Divčibare sensitivity tests for Sections S1–S2.

Each station counts once for any one pair. Bootstrap
ranges describe station sensitivity conditional on the recorded picks, with
no correction for common travel times, phase errors or network selection.
"""

from collections import defaultdict
from math import comb

import numpy as np

from derive import RMS_MULTIPLE, compare, detect, detection_peaks, divs_hour, save
from site_geometry import distance
from study_inputs import (
    CD_SEARCH_CENTER,
    REFERENCE_SPEED,
    ROOT,
    RSZ_CODES,
    SEISMIC_CONTROLS,
    T0,
    clock,
    first_arrivals,
    pick_times,
    read_csv,
    rsz_site,
    sec,
    table,
)
from wave_signals import butter_bandpass

RSZ = ROOT / "data/rsz"


def station_percentiles(values):
    """Percentiles of the median over all n**n station resamples, ties included.

    Count samples whose middle pair is drawn from a single rank i by
    enumerating counts below and above i. For even n there can also be two
    different middle ranks i < j, with exactly n/2 draws on each side.
    """
    x = sorted(values)
    n = len(x)
    k = n // 2
    weights = defaultdict(int)
    for i, xi in enumerate(x):
        for low in range(n - k):
            for high in range(n - k):
                weights[xi] += comb(n, low) * comb(n - low, high) * i**low * (n - 1 - i) ** high
        if n % 2 == 0:
            for j in range(i + 1, n):
                left = (i + 1) ** k - i**k
                right = (n - j) ** k - (n - j - 1) ** k
                weights[(xi + x[j]) / 2] += comb(n, k) * left * right
    if sum(weights.values()) != n**n:
        raise ArithmeticError("Incomplete rank distribution")

    def quantile(fortieths):
        count = 0
        for x0, mass in sorted(weights.items()):
            count += mass
            if 40 * count >= fortieths * n**n:
                return x0

    return quantile(1), quantile(39)


def summary(values):
    """Return the station statistics and each leave-one-out median in input order."""
    x = np.asarray(values, dtype=float)
    m = np.median(x)
    deleted = [np.median(np.delete(x, i)) for i in range(len(x))]
    stats = (
        len(x),
        m,
        np.median(abs(x - m)),
        min(x),
        max(x),
        min(deleted),
        max(deleted),
        *station_percentiles(x),
        np.std(x, ddof=1),
    )
    return stats, deleted


def origins(picks, distances):
    """Subtract travel times at nearby stations for each assumed speed (Section S1)."""
    absolute, source = [], {}
    for event in ("B", "E"):
        for speed in (5.5, REFERENCE_SPEED, 6.1):
            estimates = [
                t - distances[site] / speed
                for site, t in picks[event].items()
                if distances.get(site, np.inf) <= 100
            ]
            origin = np.median(estimates)
            mad = np.median(abs(np.array(estimates) - origin))
            absolute.append((event, speed, len(estimates), origin, clock(origin), mad))
            if speed == REFERENCE_SPEED:
                source[event] = round(float(origin), 1)
    save("origins", "group speed_km_s n seconds_after_midnight_CET CET MAD_s", absolute)
    return source


def bulletins():
    """Return first picks, reference-speed origins and same-station intervals from B.

    Write the station timing and magnitude tables, individual omissions in
    pairs, origin estimates in origins and agency comparisons in station_catalogues.
    """
    positions = read_csv(RSZ / "stations.csv")
    alerts = {x["alert"]: x for x in read_csv(RSZ / "alerts.csv")}
    phases = read_csv(RSZ / "rsz_phase_fields.csv")
    distances = {rsz_site(s["station"]): distance(s["lat"], s["lon"]) for s in positions}

    def key(r):
        return r["alert"], r["Net"], r["Stat"], r["Time_UTC"]

    detail = {key(r): r for r in phases}
    arrivals = read_csv(RSZ / "arrivals.csv")
    if len(detail) != len(phases) or set(detail) != {key(r) for r in arrivals}:
        raise ValueError("The phase transcription does not match the arrival input")
    first = first_arrivals(arrivals)
    picks = pick_times(first)
    deltas = {}
    paired, times, sizes, omissions = [], [], [], []
    for name in "ADE":
        sites = sorted(first[name].keys() & first["B"].keys())
        items = []
        for site in sites:
            b, j = first["B"][site], first[name][site]
            dt = round(sec(j["Time_UTC"]) - sec(b["Time_UTC"]), 1)
            pb, pj = detail[key(b)], detail[key(j)]
            mb = float(pb["ML"]) or None
            mj = float(pj["ML"]) or None
            dm = round(mb - mj, 1) if mb and mj else None
            row = (distances.get(site), float(pb["Dist"]), dt, dm)
            paired.append(
                (name, site, alerts[j["alert"]]["type"], *row, mb, mj, b["Time_UTC"], j["Time_UTC"])
            )
            items.append(row)
        nearby = [a for a in items if a[0] is not None and a[0] <= 100]
        for sample, subset in [("all", items), ("within_100km", nearby)]:
            lags = np.array([a[2] for a in subset])
            timing, deleted = summary(lags)
            magnitudes, _ = summary([a[3] for a in subset if a[3] is not None])
            times.append((name, sample, *timing))
            sizes.append((name, sample, *magnitudes))
            if sample == "all":
                deltas[name] = lags
                for site, lag, omitted in zip(sites, lags, deleted, strict=True):
                    b_time = clock(picks["B"][site])
                    j_time = clock(picks[name][site])
                    omissions.append((name, site, b_time, j_time, lag, omitted))
    save(
        "station_pairs",
        "group station alert_type km B_bulletin_deg j_minus_B_s B_minus_j_ML B_ML j_ML B_UTC j_UTC",
        paired,
    )
    cols = "group subset n median MAD smallest largest min_leave_one_out max_leave_one_out "
    cols += "bootstrap_2.5pct bootstrap_97.5pct sample_SD"
    save("station_timing", cols, times)
    save("station_magnitudes", cols, sizes)
    save(
        "pairs",
        "group station reference_CET arrival_CET difference_s median_without_station_s",
        omissions,
    )
    compare_catalogues(alerts)
    return picks, origins(picks, distances), deltas


def compare_catalogues(alerts):
    """Keep station magnitudes distinct from agency origin and magnitude solutions."""
    ledger = read_csv(RSZ / "rsz_ledger.csv")
    solutions = read_csv(RSZ / "solutions.csv")
    ids = dict(zip("BCDE", sorted(ledger, key=lambda r: r["origin_utc"]), strict=True))
    origins = []

    def by(s):
        return sec(s["origin_utc"])

    for name in "ABCDE":
        if name in RSZ_CODES:
            rec = alerts[RSZ_CODES[name]]
            origins.append(
                (
                    name,
                    "alert_" + rec["type"],
                    rec["origin_utc"],
                    rec["M"],
                    "M",
                    round(by(rec) - by(alerts[RSZ_CODES["B"]]), 1),
                    rec["source"],
                )
            )
        if name in ids:
            rec = ids[name]
            origins.append(
                (
                    name,
                    "ledger",
                    rec["origin_utc"],
                    rec["M"],
                    "M",
                    round(by(rec) - by(ids["B"]), 1),
                    rec["source"],
                )
            )
    # Keep agency origins and reported scales separate. The station ML pairs
    # above do not supply a processed magnitude for groups A, C or D.
    for row in solutions:
        source = row["source"]
        if source == "RSZ automatic ledger":
            if by(row) != by(ids["C"]):
                raise ValueError("Inconsistent transcription for C")
            continue
        matches = [g for g in "BE" if abs(by(row) - by(ids[g])) < 10]
        if len(matches) == 1:
            ref = next(
                (r for r in solutions if r["source"] == source and abs(by(r) - by(ids["B"])) < 10),
                None,
            )
            origins.append(
                (
                    matches[0],
                    source,
                    row["origin_utc"],
                    row["magnitude"],
                    row["type"],
                    round(by(row) - by(ref), 1) if ref else None,
                    row["url"],
                )
            )
    save(
        "station_catalogues",
        "group source origin_utc magnitude scale lag_within_source_s url",
        origins,
    )


def template_matches(scan, targets, template, b, fs):
    """Best match within one second of each target, even if the search missed it."""
    corr = scan["cc"]
    for title, lag in targets.items():
        if title == template:
            continue
        center = b + round(lag * fs)
        i = center - fs + np.argmax(corr[center - fs : center + fs + 1])
        yield (
            title,
            (i - b) / fs,
            corr[i],
            scan["threshold"],
            scan["level"][i],
            int(i in scan["peaks"]),
        )


def full_record_detections(scan, targets, b, fs):
    """Apply the optional RMS gate, then label peaks within one second of a target."""
    corr, level = scan["cc"], scan["level"]
    for gate in (0, RMS_MULTIPLE):
        peaks = detection_peaks(
            corr, level, scan["eligible"], fs, threshold=scan["threshold"], gate=gate
        )
        for i in peaks:
            lag = (i - b) / fs
            label = next((name for name, dt in targets.items() if abs(dt - lag) <= 1), "")
            yield gate, lag, corr[i], level[i], scan["threshold"], label


def held_out_controls(scan, off, duration, fs):
    """Set thresholds on two quiet blocks and count matches on the third."""
    corr, level = scan["cc"], scan["level"]
    starts = off + np.arange(len(corr)) / fs
    (start, stop), late = SEISMIC_CONTROLS
    middle = (start + stop) // 2
    blocks = [(start, middle), (middle, stop), late]
    masks = [(starts >= lo) & (starts + duration <= hi) for lo, hi in blocks]
    for j, test in enumerate(masks):
        train = masks[(j + 1) % 3] | masks[(j + 2) % 3]
        threshold = corr[train].max()
        gate = RMS_MULTIPLE * np.median(level[train])
        counts = [
            len(detection_peaks(corr, level, test, fs, threshold=threshold, gate=g))
            for g in (0, gate)
        ]
        start_cet = clock(T0 + blocks[j][0])
        yield start_cet, threshold, gate * scan["background"], corr[test].max(), *counts


def interval_windows(trace, fs, where, lags, band):
    """Compare B with each event and C with D at different starts and durations."""
    windows = [(0, 6), (0, 8), (0, 12), (0, 16), (8, 8)]
    for target in "ACDE":
        for shift, duration in windows:
            start = where["B"] / fs + shift
            dt, r = compare(trace[None, :], fs, start, duration, lags[target], 4)
            yield "DIVS", band, "B", target, shift, duration, dt, r
    for shift, duration in [(0, 4), *windows]:
        start = where["C"] / fs + shift
        dt, r = compare(trace[None, :], fs, start, duration, CD_SEARCH_CENTER, 4)
        yield "DIVS", band, "C", "D", shift, duration, dt, r


def pressure_windows():
    """Reuse the direct C–D measurements from the pressure scan in reproduce.py."""
    for row in table("intermediate"):
        if row["site"] in ("IZH", "IBH"):
            length = int(row["duration_s"])
            yield (
                row["site"],
                "0.15-5",
                "C",
                "D",
                (50 - length) / 2,
                length,
                float(row["direct_lag_s"]),
                float(row["direct_r"]),
            )


def repeat_windows(trace, fs, where, band):
    """Check the +54 s repeat in three disjoint blocks at fixed and refitted lags."""
    b = where["B"]
    for ref in "ABE":
        known = (where[ref] - b) / fs
        for shift in range(0, 24, 8):
            i = where[ref] + shift * fs
            j = b + (54 + shift) * fs
            corr = np.corrcoef(trace[i : i + 8 * fs], trace[j : j + 8 * fs])[0, 1]
            dt, r = compare(trace[None, :], fs, i / fs, 8, 54 - known, 1)
            yield band, ref, shift, corr, known + dt, r


def sensitivity(b_pick, ground, off):
    """Reuse each Divčibare scan across the template, detection and control tests."""
    fs = 40
    b_start = b_pick - 0.5
    b = round((b_start - T0 - off) * fs)
    # Read the nominal grid from the same site used for template selection.
    lag = {
        r["group"]: float(r["local_lag_s"])
        for r in table("group_windows")
        if r["station"] == "DIVS" and r["duration_s"] == "8"
    }
    where = {g: b + round(dt * fs) for g, dt in lag.items()}
    raw, hz, offset = divs_hour()
    if fs != hz or len(raw) != len(ground) or abs(offset - off) > 1.0e-6:
        raise ValueError("DIVS grid mismatch")
    bands = {"1-9": ground}
    for lo, hi in [(0.5, 2), (2, 8), (5, 13)]:
        bands[f"{lo}-{hi}"] = butter_bandpass(raw, fs, lo, hi)

    targets = {**lag, "probe54": 54.0}
    windows, controls, detections, pairs, late = [], [], [], [], []
    for band, y in bands.items():
        for dur in (8, 12, 16):
            for name in sorted(lag):
                t = T0 + off + where[name] / fs
                det = detect(y[None, :], fs, t, dur, off, True)
                key = (band, dur, name)
                windows.extend((*key, *r) for r in template_matches(det, targets, name, b, fs))
                detections.extend((*key, *r) for r in full_record_detections(det, targets, b, fs))
                controls.extend((*key, *r) for r in held_out_controls(det, off, dur, fs))
        pairs.extend(interval_windows(y, fs, where, lag, band))
        late.extend(repeat_windows(y, fs, where, band))
    pairs.extend(pressure_windows())

    save(
        "station_templates",
        "band_Hz duration_s template target lag_from_B_s "
        "max_r_in_1s_either_side control_max RMS_over_control selected_with_gate",
        windows,
    )
    save(
        "station_detections",
        "band_Hz duration_s template gate_multiple lag_from_B_s "
        "r RMS_over_control control_max within_1s_of",
        detections,
    )
    save(
        "station_controls",
        "band_Hz duration_s template withheld_12min_start_CET "
        "training_max_r training_gate_counts test_max_r peaks_no_gate peaks_with_gate",
        controls,
    )
    save(
        "station_windows",
        "site band_Hz reference target start_shift_s duration_s direct_lag_s direct_r",
        pairs,
    )
    save(
        "station_probe54",
        "band_Hz reference start_shift_s r_fixed_54s best_lag_within_1s best_r",
        late,
    )
