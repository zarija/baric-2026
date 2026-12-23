"""Table S4 and retrospective array checks for the 12 December 2026 Barič dataset.

Estimates a single horizontal wavefront from independently picked pair delays.
The fit is unconstrained in direction. The fixed test intervals in the tables
are hypotheses selected after inspection of the same recordings.
"""

from pathlib import Path

import numpy as np
from scipy import signal
from scipy.fft import irfft, next_fast_len, rfft, rfftfreq

from result_tables import write_table
from site_geometry import RADIUS_KM
from site_geometry import REFERENCE as SOURCE
from study_inputs import B_AFTER_T0, CELERITY_LAGS, IPH_WINDOW_LAGS, PRESSURE_CONTROLS, T0, sec
from study_inputs import clock as cet_clock
from wave_signals import rms

ROOT = Path(__file__).resolve().parent

SPAN = 6600
R = RADIUS_KM * 1000.0
HZ = 100  # interpolation grid only
COUNTS = {"IZH": 4, "IBH": 6, "IPH": 3, "PSZI": 4}

# Columns returned by fit(), one row per window. The last two columns are
# horizontal slowness toward the source (east and north, in s/m).
CENTER_S, BEARING_DEG, TRACE_M_S, RESIDUAL_MS, MEAN_PEAK_R, MEDIAN_RMS = range(6)
WAVEFRONT = slice(BEARING_DEG, MEAN_PEAK_R + 1)
WAVEFRONT_WITH_RMS = slice(BEARING_DEG, MEDIAN_RMS + 1)
SLOWNESS = slice(MEDIAN_RMS + 1, None)


def clock(t):
    """Display seconds relative to the recording start as a CET clock."""
    return cet_clock(T0 + t)


def read_inputs(root):
    """Read UTC-aligned pressure records and validate each instrument response."""
    from wave_signals import read_observation, rectify

    folder = root.parent / "data/pressure"
    for station, n in COUNTS.items():
        traces, coords, stamps = [], [], []
        for i in range(1, n + 1):
            (path,) = folder.glob(f"*.{station}{i}.*mseed")
            _, raw, fs, off, c, _ = read_observation(path, SPAN, pressure=True)
            traces.append(rectify(raw, fs, "wide", c))
            coords.append([float(c.findtext(k)) for k in ["Latitude", "Longitude", "Elevation"]])
            stamps.append((fs, off))
        if len(set(stamps)) != 1:
            raise ValueError(f"Channel clocks or rates disagree for {station}")
        yield station, np.array(traces), np.array(coords), *stamps[0]


def geometry(llh):
    """Local horizontal offsets, great-circle bearing and range from array centroid."""
    lat, lon = np.radians(llh[:, :2].T)
    a, b = lat.mean(), lon.mean()
    c, d = np.radians(SOURCE)
    xy = R * np.column_stack(((lon - b) * np.cos(a), lat - a))
    bearing = (
        np.degrees(
            np.arctan2(
                np.sin(d - b) * np.cos(c),
                np.cos(a) * np.sin(c) - np.sin(a) * np.cos(c) * np.cos(d - b),
            )
        )
        % 360
    )
    distance = (
        2
        * R
        * np.arcsin(
            np.sqrt(np.sin((a - c) / 2) ** 2 + np.cos(a) * np.cos(c) * np.sin((b - d) / 2) ** 2)
        )
    )
    return xy, bearing, distance


def band(wide, fs, edges):
    """Apply extra half-cosine transitions inside the calibrated 0.15–5 Hz band."""
    a, b, c, d = edges
    x = rfftfreq(wide.shape[-1], 1 / fs)
    w = 0.5 - 0.5 * np.cos(np.pi * np.clip(np.minimum((x - a) / (b - a), (d - x) / (d - c)), 0, 1))
    return irfft(rfft(wide) * w)


def fit(y, xy, times, duration):
    """Pairwise cross-correlation on a 100 Hz grid. Input y is band-limited.

    Correlations are normalized by the energy in each entire demeaned window.
    The correlation peak for an i,j pair gives t_i - t_j. With u pointing to
    the source, t_i - t_j = (x_j - x_i) . u / v_trace.
    """
    n = HZ * duration
    i, j = np.triu_indices(len(xy), 1)
    design = xy[j] - xy[i]
    inverse = np.linalg.pinv(design)
    limit = np.ceil(HZ * (np.linalg.norm(design, axis=1) / 250 + 0.08)).astype(int)
    lag = np.arange(-limit.max() - 1, limit.max() + 2)
    size = next_fast_len(n + limit.max() + 2, real=True)
    eligible = abs(lag[None, :]) <= limit[:, None]
    window = np.lib.stride_tricks.sliding_window_view(y, n, axis=-1)
    rows = []
    for t in np.array_split(times, max(1, len(times) // 32)):
        sel = np.rint(t * HZ).astype(int) - n // 2
        x = window[:, sel, :].transpose(1, 0, 2)
        level = np.median(rms(x), axis=1)
        x = x - x.mean(axis=2, keepdims=True)
        x /= np.maximum(np.linalg.norm(x, axis=2, keepdims=True), 1.0e-15)
        a = rfft(x, n=size)
        c = irfft(a[:, i] * np.conjugate(a[:, j]), n=size)[:, :, lag]
        k = np.argmax(np.where(eligible, c, -2), axis=-1)
        p, q = np.indices(k.shape)
        left, top, right = (c[p, q, k + h] for h in (-1, 0, 1))
        step = np.clip(
            (right - left) / np.maximum(2 * (2 * top - left - right), 1.0e-12), -0.5, 0.5
        )
        delay = (lag[k] + step) / HZ
        s = delay @ inverse.T
        error = rms(delay - s @ design.T)
        az = np.degrees(np.arctan2(s[:, 0], s[:, 1])) % 360
        speed = 1 / np.maximum(np.linalg.norm(s, axis=1), 1.0e-12)
        rows.append(np.column_stack((t, az, speed, error * 1000, top.mean(axis=1), level, s)))
    return np.vstack(rows)


def tested(site):
    """CET window centers from the review and the original template search.
    Labels are proposed associations. E at two IBH centers tests sensitivity.
    PSZI receives no event label. Times in calculations are seconds from T0.
    """

    def offset(x):
        return sec(x) - T0

    if site == "IZH":
        return [
            (g, kind, offset(t))
            for g, first, second in [
                ("A", "03:48:17", "03:48:51"),
                ("B", "03:51:31", "03:51:53"),
                ("C", "03:53:16", "03:53:38"),
                ("D", "03:55:14", "03:55:40"),
                ("E", "04:02:15", "04:02:39"),
            ]
            for kind, t in [("early", first), ("late", second)]
        ]
    if site == "IBH":
        return [
            (k, typ, offset("04:08:12") + dt)
            for k, typ, dt in [
                ("?", "lag_-181.98", -181.98),
                ("B", "template", 0),
                ("C", "lag", 104.36),
                ("D", "lag", 226.88),
                ("?", "lag_+562.10", 562.10),
                ("E", "predicted", CELERITY_LAGS["E"]),
                ("E", "review", 655.00),
            ]
        ]
    if site == "IPH":
        return [
            (k, "template" if k == "B" else "predicted", offset("04:08:20") + dt)
            for k, dt in IPH_WINDOW_LAGS.items()
        ]
    return [("?", "sequence", offset(t)) for t in ["04:01:51", "04:02:48", "04:04:18", "04:16:16"]]


def criteria(fits, bearing, site, angle=12):
    azimuth, speed, residual_ms, mean_r = fits[:, WAVEFRONT].T
    return (
        (np.abs((azimuth - bearing + 180) % 360 - 180) <= angle)
        & (speed >= 320)
        & (speed <= 450)
        & (residual_ms < (20 if site == "IZH" else 50))
        & (mean_r > 0.6)
    )


def controls(t, dur):
    """Select windows wholly contained in either background interval."""
    return np.logical_or.reduce(
        [(t - dur / 2 >= start) & (t + dur / 2 <= stop) for start, stop in PRESSURE_CONTROLS]
    )


def fixed(site, hi, xy, bearing, dist, off, storage):
    hypotheses = tested(site)
    target = np.array([t for _, _, t in hypotheses]) - off
    primary = 10 if site == "IZH" else 20
    for dur in [6, 10, 16] if site == "IZH" else [10, 20, 30, 50]:
        full = fit(hi, xy, target, dur)
        # Omitting one of only three sensors leaves a line, not a 2-D array.
        subset = []
        if len(xy) > 3:
            for leave in range(len(xy)):
                use = np.arange(len(xy)) != leave
                subset.append(fit(hi[use], xy[use], target, dur))
        passing = criteria(full, bearing, site)
        loo = np.array([criteria(x, bearing, site) for x in subset])
        for i, (g, kind, t) in enumerate(hypotheses):
            row = full[i]
            # Approximate path speed conditional on the group assignment.
            cel = ""
            if g != "?":
                origin = B_AFTER_T0 + CELERITY_LAGS[g]
                cel = dist / (t - origin)
            storage.append(
                [
                    site,
                    g,
                    kind,
                    clock(t),
                    dur,
                    int(dur == primary),
                    len(xy),
                    dist / 1000,
                    bearing,
                    row[BEARING_DEG],
                    row[TRACE_M_S],
                    cel,
                    row[RESIDUAL_MS],
                    row[MEAN_PEAK_R],
                    row[MEDIAN_RMS],
                    int(passing[i]),
                    int(loo[:, i].sum()) if subset else "",
                    len(subset),
                ]
            )


def beam(series, fs, xy, slowness):
    """Time-align all channels relative to the centroid using fractional delays."""
    f = rfftfreq(series.shape[1], 1 / fs)
    dt = -xy @ slowness
    return irfft(np.mean(rfft(series) * np.exp(2j * np.pi * dt[:, None] * f), axis=0))


def record(root, name, fields, rows):
    write_table("array_" + name, fields, rows, digits=6, directory=root.parent / "results")


def main(root=None):
    root = Path(root or ROOT).resolve()
    (root.parent / "results").mkdir(exist_ok=True)
    packets, summary, scan = [], [], []
    dimensions = []
    for site, y, ll, fs, off in read_inputs(root):
        xy, bearing, d = geometry(ll)
        aperture = np.linalg.norm(xy[:, None] - xy[None, :], axis=2).max()
        dimensions.append((site, len(xy), fs, aperture, d / 1000, bearing))
        lo, hi = (1, 5) if site == "IZH" else (0.5, 4)
        dur = 6 if site == "IZH" else 20
        filtered = band(y, fs, (lo * 0.8, lo, hi, hi + 1))
        u = signal.resample(filtered, SPAN * HZ, axis=-1)
        t = np.arange(60 + dur / 2, SPAN - 60 - dur / 2 + 1, 2)
        fits = fit(u, xy, t, dur)
        mask = controls(t, dur)
        background = np.median(fits[mask, MEDIAN_RMS])
        score = fits[:, MEDIAN_RMS] / background
        ok = criteria(fits, bearing, site)
        fixed(site, u, xy, bearing, d, off, packets)
        for angle in [12, 25, 180]:
            keep = criteria(fits, bearing, site, angle)
            hits = mask & keep
            summary.append(
                [
                    site,
                    len(xy),
                    fs,
                    off,
                    d / 1000,
                    bearing,
                    lo,
                    hi,
                    dur,
                    angle,
                    len(t),
                    int(keep.sum()),
                    int(mask.sum()),
                    int(hits.sum()),
                    background,
                    score[hits].max() if hits.any() else "",
                    score[keep].max() if keep.any() else "",
                ]
            )
        for k, row in enumerate(fits):
            timestamp = clock(row[CENTER_S] + off)
            scan.append(
                [site, timestamp, int(mask[k]), *row[WAVEFRONT_WITH_RMS], score[k], int(ok[k])]
            )
    record(
        root,
        "geometry",
        "site channels sample_Hz aperture_m distance_km back_azimuth_deg",
        dimensions,
    )
    record(
        root,
        "packets",
        "site hypothesis window center_CET seconds primary channels range_km "
        "geometric_deg fitted_deg trace_m_s conditional_path_m_s residual_ms mean_peak_r "
        "median_RMS_Pa pass_test leave_one_sensor_pass leave_one_sensor_total",
        packets,
    )
    record(
        root,
        "controls",
        "site channels native_hz start_offset_s range_km geometric_deg "
        "low_Hz high_Hz seconds tolerance_deg windows passing controls passing_controls "
        "median_control_Pa highest_passing_control_ratio highest_passing_ratio",
        summary,
    )
    record(
        root,
        "scan",
        "site center_CET control fitted_deg trace_m_s residual_ms mean_peak_r "
        "median_RMS_Pa RMS_over_control pass_test",
        scan,
    )
    print("Array windows and controls", [(s[0], s[10:14]) for s in summary if s[9] == 12])


if __name__ == "__main__":
    main()
