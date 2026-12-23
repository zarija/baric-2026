"""Check timing and the 54 s repeat at Divčibare (MN.DIVS, Sections S1–S2).

The BHZ recording is sampled at 40 Hz despite the 20 Hz metadata. We compare overlapping
archive copies and check alignment against the 100 Hz HH channels at this one station.
All comparisons use counts and times relative to 02:10 UTC on 12 December 2026.

In divs_alignment, a positive lag compares channel A later than channel B. The 1 ms
interpolation grid is diagnostic only. Differences in instrument response can affect
alignment, especially for acceleration versus differentiated velocity. We apply no
timing corrections and measure the repeat at each channel's native sample rate.
"""

from hashlib import sha256

import followup_records
import numpy as np
import public_check
from scipy import signal
from scipy.interpolate import CubicSpline

from wave_signals import butter_bandpass

FOLDER = public_check.ROOT / "data/additional"


def overlap(trace, reference):
    """Compare common samples inside 02:32–03:13 UTC."""
    t, hz, x = trace
    s, f, y = reference
    if hz != f:
        raise ValueError("Sample rates differ")
    start = max(public_check.LEFT, t, s)
    i, j = round((start - t) * hz), round((start - s) * hz)
    # Select the first sample in the interval even for nonzero phase.
    if t + i / hz < public_check.LEFT - 1.0e-6:
        i += 1
        j += 1
    n = min(len(x) - i, len(y) - j, int(np.ceil((public_check.RIGHT - t) * hz - i)))
    err = (t + i / hz - s - j / hz) * 1.0e6
    mismatch = np.count_nonzero(x[i : i + n] != y[j : j + n])
    if n <= 0 or abs(err) > 10 or mismatch:
        raise ValueError("Revisit alignment of duplicate traces")
    return [n, mismatch, err]


def load():
    logged = {
        r["file"]: r
        for r in followup_records.saved_requests(FOLDER)
        if r["file"].startswith("MN.DIVS.")
    }
    f = public_check.ROOT / "data/seismic/MN.DIVS.mseed"
    if sha256(f.read_bytes()).hexdigest() != followup_records.DIVS_SHA:
        raise ValueError("Wrong archived seismogram")
    [(seed, origin, rate, data)] = followup_records.records(f, followup_records.EVENT)
    if seed != followup_records.DIVS or len(data) != 144000:
        raise ValueError("Unexpected archived seismogram")
    original = origin, rate, data

    streams, meta = {}, {}
    for name, row in sorted(logged.items()):
        path = FOLDER / name
        payload = followup_records.verified_bytes(FOLDER, row)
        source = "INGV" if "webservices.ingv.it/" in row["url"] else "EarthScope"
        if source == "EarthScope" and "service.earthscope.org/" not in row["url"]:
            raise ValueError("Unexpected provider")
        if path.suffix == ".mseed":
            traces = followup_records.records(path, followup_records.EVENT)
            native = {sid: hz for sid, t, hz, x in traces}
            good = followup_records.complete(traces, native, public_check.LEFT, public_check.RIGHT)
            if len(good) != 3 or len(traces) != 3:
                raise ValueError("Expected three complete components in " + name)
            for sid, trace in good.items():
                if not sid.startswith("MN.DIVS.."):
                    raise ValueError(sid)
                streams[source, sid[-3:]] = trace
        else:
            for ch in followup_records.station_xml(payload).findall(
                "./{*}Network[@code='MN']/{*}Station[@code='DIVS']/{*}Channel"
            ):
                if ch.get("locationCode") or not followup_records.covers_event(ch):
                    continue
                key = source, ch.get("code")
                if key in meta:
                    raise ValueError("Ambiguous epoch")
                sens = ch.find("{*}Response/{*}InstrumentSensitivity")
                meta[key] = [
                    float(ch.findtext("{*}SampleRate")),
                    sens.findtext("{*}InputUnits/{*}Name"),
                    float(sens.findtext("{*}Value")),
                    float(sens.findtext("{*}Frequency")),
                ]
    if len(streams) != 12 or len(meta) != 12:
        raise ValueError("Check acquisition")
    rows = []
    for (source, ch), info in sorted(meta.items()):
        sample, comparison = [""] * 4, [""] * 8
        if (source, ch) in streams:
            trace = t, hz, x = streams[source, ch]
            sample = [hz, len(x), t - public_check.LEFT, t + len(x) / hz - public_check.RIGHT]
            if hz != (40 if ch.startswith("BH") else 100):
                raise ValueError("Unexpected waveform rate")
            if ch.startswith("BH"):
                other = "INGV" if source == "EarthScope" else "EarthScope"
                comparison[:4] = [other] + overlap(trace, streams[other, ch])
            if ch == "BHZ":
                comparison[4:] = ["MN.DIVS.mseed"] + overlap(trace, original)
        rows.append([source, ch, *info, *sample, *comparison])
    public_check.save(
        "divs_channels",
        "archive channel XML_hz input_unit sensitivity ref_hz sample_hz "
        "returned_samples start_minus_request_s stop_minus_request_s other_archive "
        "common_n mismatches offset_us earlier_record earlier_common_n "
        "earlier_mismatches earlier_offset_us",
        rows,
    )
    return {ch: trace for (source, ch), trace in streams.items() if source == "INGV"}


def filtered(trace, band):
    _, hz, x = trace
    return butter_bandpass(x.astype(float), hz, *band)


def alignment(traces):
    rows = []
    # Strong packet around B. Cubic interpolation onto a common time grid
    # after filtering. Both windows have the same length at every lag.
    grid = np.arange(1838000, 1866000) / 1000
    shifts = np.arange(-100, 101)
    for band in [(1, 7), (5, 13)]:
        splines = {
            ch: CubicSpline(t + np.arange(len(x)) / hz, filtered((t, hz, x), band))
            for ch, (t, hz, x) in traces.items()
        }
        for axis in "ZEN":
            for family, derivative in [("BH", 0), ("HN", 1)]:
                first, second = family + axis, "HH" + axis
                y = splines[second](grid, nu=derivative)
                y -= y.mean()
                x = splines[first](np.arange(1837900, 1866100) / 1000)

                def totals(a):
                    c = np.r_[0.0, np.cumsum(a)]
                    return c[len(y) :] - c[: -len(y)]

                denom = np.sqrt(totals(x * x) - totals(x) ** 2 / len(y)) * np.linalg.norm(y)
                cc = signal.correlate(x, y, mode="valid") / denom
                k = np.argmax(cc)
                rows.append(
                    [
                        first,
                        second,
                        derivative,
                        *band,
                        grid[0],
                        grid[-1] + 0.001,
                        cc[100],
                        shifts[k],
                        cc[k],
                    ]
                )
    public_check.save(
        "divs_alignment",
        "A B derivative_order_B low_hz high_hz start_s stop_s r_zero best_lag_ms r_best",
        rows,
    )


def repeat(traces):
    start_b = followup_records.picks()["MN.DIVS"] - 0.5
    rows = []
    # Compare the common BHZ interval against the original event hour.
    [(_, start0, rate0, hour)] = followup_records.records(
        public_check.ROOT / "data/seismic/MN.DIVS.mseed", followup_records.EVENT
    )
    for ch, (origin, hz, x) in sorted(traces.items()):
        for low, high, duration, shift in [
            (1, 7, 12, 0),
            (5, 13, 16, 0),
            (5, 13, 8, 0),
            (5, 13, 8, 8),
            (5, 13, 8, 16),
        ]:
            y = filtered((origin, hz, x), (low, high))
            start = start_b + shift
            i, n = round((start - origin) * hz), round(duration * hz)
            lags = np.arange(round(53 * hz), round(55 * hz) + 1)
            cc = np.array([np.corrcoef(y[i : i + n], y[i + j : i + j + n])[0, 1] for j in lags])
            fixed = cc[round(hz)]
            j = cc.argmax()
            best = lags[j] / hz
            if ch == "BHZ" and duration == 8:
                y0 = filtered((start0, rate0, hour), (low, high))
                i0 = round((start - start0) * rate0)
                k0 = i0 + round(54 * rate0)
                ref = np.corrcoef(y0[i0 : i0 + n], y0[k0 : k0 + n])[0, 1]
                if abs(fixed - ref) > 1.0e-6:
                    raise ValueError("DIVS correlation differs between overlapping records")
            full = public_check.correlation(x, origin, hz, start, low, high, duration)
            mask = (public_check.LAGS <= -240) | (public_check.LAGS >= 900)
            near = np.flatnonzero(abs(public_check.LAGS - 54) <= 1)
            k = near[full[near].argmax()]
            rows.append(
                [
                    ch,
                    hz,
                    low,
                    high,
                    duration,
                    shift,
                    fixed,
                    best,
                    cc[j],
                    public_check.LAGS[k],
                    full[k],
                    np.nanmax(full[mask]),
                ]
            )
    public_check.save(
        "divs_repeat",
        "channel sample_hz low_hz high_hz duration_s B_start_shift_s "
        "r_fixed_54s native_peak_lag_s native_peak_r grid25ms_peak_lag_s "
        "grid25ms_peak_r grid25ms_same_record_control_max",
        rows,
    )


if __name__ == "__main__":
    traces = load()
    alignment(traces)
    repeat(traces)
    print(
        "DIVS counts and overlap checked. "
        "One receiver, nine components across three channel families."
    )
