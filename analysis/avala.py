"""Compare the 12 December Avala chart and Divčibare digital record.

Select the pairs and first rises from the chart alone. Rules are retrospective.
Compare with the bulletin afterward. The Divčibare data and travel fits do
not enter that selection. Run after reproduce.py has produced its tables.
"""

import numpy as np
from scipy.stats import t as student_t

from delays import NOMINAL, ROWS
from packets import heights, read_charts
from result_tables import write_table
from rsz import END as STOP
from rsz import LEFT, STEP
from rsz import time as seconds
from study_inputs import CET_OFFSET, REFERENCE_SPEED, read_csv, sec, table
from study_inputs import clock as clock_tenths

ROW = NOMINAL[0]


def delay(distance_km, air=0.335, seismic=REFERENCE_SPEED):
    """Air minus seismic travel time (s) for equal paths and speeds in km/s."""
    return distance_km * (1 / air - 1 / seismic)


def write(name, fields, rows):
    write_table("avala_" + name, fields, rows, digits=5)


def clock(t):
    minute, second = divmod(round(t), 60)
    return f"{minute // 60:02d}:{minute % 60:02d}:{second:02d}"


def scan(red):
    """Scan the whole half-hour, keeping the first column of a tied maximum."""
    if not np.array_equal(np.flatnonzero(red[ROW]), np.arange(LEFT, STOP)):
        raise ValueError("Check the RSZ time axis")
    cases = []
    for row in ROWS:
        h = heights(red, row)
        for radius in range(3, 9):
            maxima = [
                k
                for k in range(LEFT, STOP)
                if h[k] > h[max(LEFT, k - radius) : k].max(initial=0)
                and h[k] >= h[k + 1 : min(STOP, k + radius + 1)].max(initial=0)
            ]
            for cut in (15, 20, 25, 30, 35):
                peaks = [k for k in maxima if h[k] > cut]
                cases.append((row, cut, radius, len(peaks), " ".join(map(str, peaks))))
                if (row, cut, radius) == (ROW, 20, 4):
                    selected = h, peaks
    write("sensitivity", "row cutoff_px radius_cols count columns", cases)
    h, peaks = selected
    if len(peaks) != 10:
        raise ValueError("Reassess the proposed pairing before labeling this chart")
    return h, list(zip(peaks[::2], peaks[1::2]))


def first_rises(red, pairs):
    """Start of the above-threshold run containing each first maximum."""

    def starts(h, threshold):
        result = []
        for first, _ in pairs:
            if h[first] <= threshold:
                raise ValueError("First peak below rise threshold")
            k = first
            while k > LEFT and h[k - 1] > threshold:
                k -= 1
            result.append(k)
        return np.array(result)

    h = heights(red, ROW)
    rises = starts(h, 10)
    variants = np.array([starts(heights(red, row), k) for row in ROWS for k in range(6, 16)])
    spread = np.max(np.abs(variants - rises), axis=0)
    lags = (np.array([late for _, late in pairs]) - rises) * STEP
    print(
        f"Chart rises {rises}, maximum shift in {len(variants)} trials {spread} columns, "
        f"shift at 20 px {starts(h, 20) - rises}. "
        f"Delays {lags.round(2)} s, mean {lags.mean():.2f}, sample SD {lags.std(ddof=1):.2f} s."
    )
    return dict(zip("ABCDE", map(int, rises)))


def compare_picks(h, pairs, rises, picks):
    """Leave C's missing AVAS pick blank. No invented travel time for C."""
    rows = []
    # Conditional range for an acoustic speed of 335 m/s and vP = 5.79 km/s.
    # This uses the delayed chart maximum as a proxy for onset, not an exact pick.
    scale = 1 / delay(1.0)
    arrivals = {}
    for g, (first, late) in zip("ABCDE", pairs):
        t, u = seconds(first), seconds(late)
        pick = picks.get(g, {}).get("SJ.AVAS")
        if pick is not None:
            arrivals[g] = pick
        check = (
            ("", "", "", "")
            if pick is None
            else (
                clock_tenths(pick),
                t - pick,
                u - pick,
                (u - pick) * scale,
            )
        )
        rows.append(
            (
                g,
                first,
                late,
                clock(t),
                clock(u),
                int(h[first]),
                int(h[late]),
                int(h[first] == ROW + 1),
                int(h[late] == ROW + 1),
                u - t,
                *check,
                rises[g],
                u - seconds(rises[g]),
                "" if pick is None else seconds(rises[g]) - pick,
            )
        )
    write(
        "pairs",
        "group first_col late_col first_peak_CET late_peak_CET first_px late_px "
        "first_at_edge late_at_edge peak_gap_s RSZ_pick_CET first_minus_pick_s "
        "late_minus_pick_s conditional_km rise_col late_minus_rise_s rise_minus_pick_s",
        rows,
    )
    return arrivals


def origin_checks(sites, d, arrivals, slow, intercept, omitted):
    """B timing sensitivity at fixed factory distances. Times are CET seconds."""
    # The two lists refer to the same stations. Do not pool their picks.
    phases = read_csv("data/rsz/emsc.csv")
    alternatives = {}
    for row in phases:
        site = row["station"]
        if (
            row["group"] != "B"
            or row["author"] != "BEO"
            or row["T_flag"] != "T"
            or site not in sites
        ):
            continue
        pick = (sec(row["pick_utc"].split()[1]) + CET_OFFSET, row["phase"])
        if site not in alternatives or pick[0] < alternatives[site][0]:
            alternatives[site] = pick
    alt = np.array([alternatives[site][0] for site in sites])
    print(
        "B: earliest EMSC timing picks and changes from RSZ (s):",
        " ".join(
            f"{site} {alternatives[site][1]} {dt:+.1f}" for site, dt in zip(sites, alt - arrivals)
        ),
    )

    speeds = np.array([5.5, REFERENCE_SPEED, 6.1])
    base = sec("03:40:00")
    medians = []
    for label, values in (("RSZ", arrivals), ("EMSC", alt)):
        # Changing speed can change the median station. Recompute for each speed.
        origins = np.median(values[:, None] - d[:, None] / speeds, axis=0)
        medians.append(origins)
        print(f"B {label}: seconds past 03:40 CET at {speeds} km/s: {origins - base}")
    m, b = np.polyfit(d, alt, 1)
    print(f"B EMSC free fit: {1 / m:.4f} km/s, {b - base:.4f} s past 03:40 CET")

    # Precision conditional on fixed distances and independent, equal-variance
    # Gaussian residuals. Neither external velocity assumptions nor clock or
    # model biases enter this calculation. The intercept is free throughout.
    df = len(d) - 2
    sxx = np.sum((d - d.mean()) ** 2)
    residual = arrivals - (intercept + slow * d)
    sigma = np.sqrt(residual @ residual / df)
    half = student_t.ppf(0.975, df) * sigma
    dt = half * np.sqrt(1 / len(d) + d.mean() ** 2 / sxx)
    ds = half / np.sqrt(sxx)
    print(
        f"B RSZ free fit: {intercept - base:.4f} s past 03:40 CET, "
        f"omit one {omitted[:, 1].min() - base:.4f} to {omitted[:, 1].max() - base:.4f} s. "
        f"Conditional marginal 95% intervals: {intercept - base - dt:.3f} to "
        f"{intercept - base + dt:.3f} s and {1 / (slow + ds):.3f} to {1 / (slow - ds):.3f} km/s."
    )
    write(
        "origins",
        "source model speed_km_s seconds_past_0340_CET",
        [
            (source, "median", v, t - base)
            for source, series in zip(("RSZ", "EMSC"), medians)
            for v, t in zip(speeds, series)
        ]
        + [("RSZ", "free", 1 / slow, intercept - base), ("EMSC", "free", 1 / m, b - base)],
    )
    write(
        "free_fit",
        "v_min_omit_km_s v_max_omit_km_s v_low95_km_s v_high95_km_s "
        "intercept_low95_s_past_0340 intercept_high95_s_past_0340",
        [
            (
                min(1 / omitted[:, 0]),
                max(1 / omitted[:, 0]),
                1 / (slow + ds),
                1 / (slow - ds),
                intercept - base - dt,
                intercept - base + dt,
            )
        ],
    )
    return np.array(medians)


def travel_times(picks):
    """Fit first arrivals freely. Use B's origin to time the delayed chart peaks."""
    # The nearby sites are the seven chart stations and BEO. TEKS has no B pick.
    km = {r["station"]: float(r["distance_km"]) for r in table("chart_primary")}
    for r in table("station_pairs"):
        if r["km"] and float(r["km"]) <= 100:
            km[r["station"].split(".")[1]] = float(r["km"])
    (reference,) = [
        round(float(r["seconds_after_midnight_CET"]), 1)
        for r in table("origins")
        if r["group"] == "B" and float(r["speed_km_s"]) == REFERENCE_SPEED
    ]
    for event, arrivals in picks.items():
        times = {}
        for station, pick in arrivals.items():
            site = station.split(".")[1]
            if km.get(site, np.inf) <= 100:
                times[site] = pick
        sites = sorted(times, key=km.get)
        d = np.array([km[s] for s in sites])
        t = np.array([times[s] for s in sites])
        slow, origin = np.polyfit(d, t, 1)
        rms = np.mean((t - origin - slow * d) ** 2) ** 0.5
        omitted = np.array([np.polyfit(np.delete(d, j), np.delete(t, j), 1) for j in range(len(d))])
        v = 1 / omitted[:, 0]
        print(
            f"{event}: n={len(d)}, v={1 / slow:.5f} km/s, omit one {v.min():.5f} to "
            f"{v.max():.5f}, RMS {rms:.3f} s."
        )
        if event == "D":
            j = sites.index("TEKS")
            print(
                f"D at TEKS, observed minus predicted by other sites "
                f"{t[j] - np.polyval(omitted[j], d[j]):.3f} s"
            )
        if event == "B":
            medians = origin_checks(sites, d, t, slow, origin, omitted)
            print(f"B: fitted intercept minus fixed-speed median {origin - medians[0, 1]:+.4f} s.")

    selected = [
        r
        for r in table("delay_choices")
        if (int(r["row"]), int(r["width"])) == NOMINAL
        and float(r["mask_after_s"]) == 30
        and int(r["selected"])
    ]
    ds = np.array([km[r["station"]] for r in selected])
    ts = np.array([seconds(int(r["column"])) - reference for r in selected])
    if not np.allclose(ts, [float(r["delay_s"]) for r in selected], rtol=0, atol=1e-6):
        raise ValueError("Inconsistent chart times")
    slope = ds @ ts / (ds @ ds)
    # Vary the time reference for the same five observed delayed peaks.
    shifted = ts + (reference - medians[..., None])
    air = 1000 * (ds @ ds) / (shifted @ ds)
    print("Delayed B speeds (m/s) by origin scenario, RSZ and EMSC:", air)
    omit = (ds @ ds - ds**2) / (ds @ ts - ds * ts)
    free, intercept = np.polyfit(ds, ts, 1)
    write(
        "air",
        "n speed_m_s rms_s min_origin_m_s max_origin_m_s min_omit_m_s max_omit_m_s "
        "intercept_s free_speed_m_s",
        [
            (
                len(ds),
                1000 / slope,
                np.mean((ts - slope * ds) ** 2) ** 0.5,
                air.min(),
                air.max(),
                1000 * omit.min(),
                1000 * omit.max(),
                intercept,
                1000 / free,
            )
        ],
    )
    print(
        f"Delayed B: n={len(ds)}, speed {1000 / slope:.2f} m/s, RMS "
        f"{np.mean((ts - slope * ds) ** 2) ** 0.5:.2f} s, omit one {1000 * omit.min():.2f} to "
        f"{1000 * omit.max():.2f} m/s. Free intercept {intercept:.2f} s, {1000 / free:.2f} m/s."
    )


def delay_comparison(pairs, arrivals):
    """Use the unrounded chart times, never the rounded display clocks."""
    (distance,) = [
        float(r["distance_km"]) for r in table("chart_primary") if r["station"] == "AVAS"
    ]
    observed = {
        g: seconds(late) - arrivals[g] for g, (_, late) in zip("ABCDE", pairs) if g in arrivals
    }
    values = list(observed.values())
    # The limits are scenarios at a fixed location, not confidence bounds.
    print(
        f"Avala, n={len(values)}: mean {np.mean(values):.2f} s, "
        f"sample SD {np.std(values, ddof=1):.2f} s, predicted {delay(distance):.2f} s, "
        f"speed sensitivity {delay(distance, 0.340, 5.5):.2f} to "
        f"{delay(distance, 0.330, 6.1):.2f} s, change per 500 m {delay(0.5):.2f} s."
    )
    return observed, delay(distance)


def divs_pairs(ground, start, b_pick):
    """Use the Fig. 2b trace and seismic lags. Check delayed peaks in a wide window."""
    lags = {r["group"]: float(r["offset_s"]) for r in table("chronology")}
    late = {r["event"]: r for r in table("delay_divs") if r["packet"] != "prompt"}
    times = start + np.arange(len(ground) // 40) + 0.5
    peaks = {}
    # Keep the display anchored to the first sample. Test all 40 bin alignments
    # separately to measure the sensitivity of each highlighted peak time.
    checks = {name: [] for name in lags}
    for phase in range(40):
        n = (len(ground) - phase) // 40
        samples = ground[phase : phase + n * 40].reshape(-1, 40)
        amplitudes = np.sqrt(np.mean(samples**2, axis=1))
        if phase == 0:
            trace = amplitudes
        for name, lag in lags.items():
            ref = b_pick + lag
            dt = times[:n] + phase / 40 - ref

            def maximum(lo, hi):
                selection = np.flatnonzero((dt >= lo) & (dt < hi))
                return selection[np.argmax(amplitudes[selection])]

            # B's first arrival follows A's by 191.15 s.
            j = maximum(120, 190 if name == "A" else 240)
            checks[name].append(dt[j])
            if phase == 0:
                i = maximum(-2, 10)
                if abs(trace[j] - float(late[name]["peak_RMS_counts"])) > 1e-5:
                    raise ValueError(f"Recheck wide-window peak for {name}")
                peaks[name] = ref, i, j
    for name, values in checks.items():
        print(
            f"DIVS {name}: delay {values[0]:.3f} s, bin alignment "
            f"{min(values):.3f} to {max(values):.3f} s."
        )
    # Integer indices locate the displayed points without rounding the clock.
    write_table(
        "divs_pairs",
        "event arrival_CET_s first_bin late_bin delay_s min_delay_s max_delay_s",
        [
            (e, ref, i, j, checks[e][0], min(checks[e]), max(checks[e]))
            for e, (ref, i, j) in peaks.items()
        ],
        digits=8,
    )


def adjacent_trace(red):
    """Compare the same columns on red traces separated by one hour.

    Restrict to columns 380 through 399 to exclude the clipped event B.
    Chart time is determined by the row label, even where traces overlap.
    """
    rows = []
    for baseline, time_utc in ((131, "01:30"), (ROW, "02:30")):
        h = heights(red, baseline)
        for col in range(380, 400):
            rows.append(
                (
                    time_utc,
                    baseline,
                    col,
                    clock(seconds(col) - (ROW != baseline) * 3600),
                    int(h[col]),
                )
            )
    write("adjacent", "trace_start_UTC row column CET height_px", rows)


def main(ground, start, picks):
    charts = read_charts()
    h, pairs = scan(charts["AVAS"])
    statement = read_csv("data/rsz/statement_heights.csv")
    if len(statement) != 732 or any(
        int(r["column"]) != k or int(r["height_px"]) != h[k] for k, r in enumerate(statement, LEFT)
    ):
        raise ValueError("Statement and daily chart heights differ")
    rises = first_rises(charts["AVAS"], pairs)
    arrivals = compare_picks(h, pairs, rises, picks)
    adjacent_trace(charts["AVAS"])
    travel_times(picks)
    delay_comparison(pairs, arrivals)
    divs_pairs(ground, start, picks["B"]["MN.DIVS"])


if __name__ == "__main__":
    from derive import divs_hour
    from study_inputs import T0, first_arrivals, pick_times
    from wave_signals import rectify

    raw, hz, offset = divs_hour()
    main(rectify(raw, hz, "ground"), T0 + offset, pick_times(first_arrivals()))
