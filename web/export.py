"""Export the original samples separately from the Figure 2 measurements.

Run python -B run.py web from the release root after generating the analysis tables.
Only the processed series pass through the article's filters.
The export is optional and the scientific analysis never reads it.
"""

import json
from base64 import b64encode
from pathlib import Path

import numpy as np
from scipy import signal

import arrays
from check import validate
from derive import bins
from mseed_local import read_stream
from repeat_signals import divs_hour
from study_inputs import CET_OFFSET, ROOT, START, T0, divs_pick, event_lags, main_origin, sec, table
from wave_signals import read_observation, rectify, rms

DURATION = 1800
WEB = Path(__file__).resolve().parent


def segment(values, rate, offset, *, raw=False):
    """Preserve the clock of the first displayed sample, including any subsecond offset."""
    # MiniSEED times here have microsecond precision. Use integer arithmetic
    # so rounding a time on the boundary cannot drop the first sample.
    delta_us = round((START - T0 - offset) * 1_000_000)
    start = -(-delta_us * rate // 1_000_000)
    if start < 0:
        raise ValueError("Recording starts after the display interval")
    window = values[start : start + DURATION * rate]
    if raw and window.dtype.kind != "i":
        raise ValueError("Expected signed integer instrument counts")
    window = np.asarray(window, dtype="<i4" if raw else "<f4")
    if window.shape != (DURATION * rate,) or not np.isfinite(window).all():
        raise ValueError("Incomplete display interval")
    trace = {
        "start": round(T0 + offset + start / rate, 6),
        "hz": rate,
        "data": b64encode(window.tobytes()).decode("ascii"),
    }
    if raw:
        trace["raw"] = True
    return trace


def pressure_traces():
    """Keep original counts and calculate calibrated beams and one-second RMS."""
    traces, coords, calibrated = {}, [], []
    for i in range(1, 5):
        path = ROOT / f"data/pressure/CEEIN.RO.IZH{i}.--.BDF.mseed"
        sid, raw, hz, off, ch, _ = read_observation(path, arrays.SPAN, pressure=True)
        if (sid, hz, off) != (f"RO.IZH{i}..BDF", 20, 0):
            raise ValueError(f"Unexpected channel, rate or clock at IZH{i}")
        traces[f"IZH{i}"] = segment(raw, hz, off, raw=True)
        coords.append([float(ch.findtext(k)) for k in ("Latitude", "Longitude")])
        calibrated.append(rectify(raw, hz, "wide", ch))

    wide = np.stack(calibrated)
    bands = {
        "": wide,
        "Low": arrays.band(wide, hz, (0.10, 0.15, 0.60, 0.80)),
        "High": arrays.band(wide, hz, (0.8, 1, 5, 6)),
    }
    for name, data in bands.items():
        traces["izhRms" + name] = segment(bins(data, hz, 1), 1, 0.5)

    # As in Figure S3, estimate delays separately for B's two arrivals at
    # 1–5 Hz. Apply each alignment to the full record in all three bands.
    xy, _, _ = arrays.geometry(np.array(coords))
    high = signal.resample(bands["High"], arrays.SPAN * arrays.HZ, axis=-1)
    for event, kind, t in arrays.tested("IZH"):
        if event == "B":
            fit = arrays.fit(high, xy, np.array([t]), 10)
            for name, data in bands.items():
                beam = arrays.beam(data, hz, xy, fit[0, arrays.SLOWNESS])
                traces[kind + name] = segment(beam, hz, off)
    return traces


def export():
    origin = float(main_origin())
    lags = {e: float(t) for e, t in event_lags().items()}
    first = divs_pick()
    # Fixed guides for comparing sensors and filters. Figure 2 labels
    # nearby amplitude maxima, which can fall at a different time.
    early = {e: T0 + t for e, kind, t in arrays.tested("IZH") if kind == "early"}
    late = {e: T0 + t for e, kind, t in arrays.tested("IZH") if kind == "late"}
    ground_times = {e: first + t for e, t in lags.items()}
    lag = round(lags["B′"])
    ground_times["B′"] = first + lag
    late["B′"] = late["B"] + lag
    possible = {
        r["event"]: sec(r["peak_CET"])
        for r in table("delay_divs")
        if r["packet"] in ("candidate", "delayed")
    }

    vertical, high, fs, pick, offset, scan = divs_hour()
    assert (first, fs) == (pick, 40)
    ground = rectify(vertical, fs, "ground")
    counts = {"BHZ": segment(vertical, fs, offset, raw=True)}
    for site, start, rate, samples in read_stream(
        ROOT / "data/additional/MN.DIVS.EarthScope.BH.mseed"
    ):
        assert site.startswith("MN.DIVS..BH") and rate == fs
        if site.endswith(("BHN", "BHE")):
            counts[site[-3:]] = segment(samples, fs, start + CET_OFFSET - T0, raw=True)

    correlation = scan["cc"][scan["lags"] == lag].item()
    assert round(correlation, 3) == 0.651
    return {
        "start": float(START),
        "duration": DURATION,
        "correlation": round(correlation, 6),
        "origin": {e: origin + t for e, t in lags.items()},
        "ground": ground_times,
        "early": early,
        "late": late,
        "possible": possible,
        "samples": {
            **counts,
            "divs": segment(ground, fs, offset),
            "high": segment(high, fs, offset),
            # The one-second values fall at the interval centers, as in Figure 2.
            "divsRms": segment(rms(ground.reshape(-1, fs)), 1, offset + 0.5),
            "highRms": segment(rms(high.reshape(-1, fs)), 1, offset + 0.5),
            **pressure_traces(),
        },
    }


def javascript(data):
    payload = json.dumps(data, allow_nan=False, separators=(",", ":"), ensure_ascii=False)
    return "// Generated by export.py\nwindow.BARIC=" + payload + ";\n"


if __name__ == "__main__":
    public = export()
    validate(public)
    (WEB / "figure2.js").write_text(javascript(public), encoding="utf8")
    print("Updated web/figure2.js.")
