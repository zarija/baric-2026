"""Local clocks, waveform preparation and signed correlation measurements."""

from pathlib import Path

import numpy as np
from scipy import signal

import mseed_local
from result_tables import write_table
from site_geometry import distance
from study_inputs import PRESSURE_CONTROLS, ROOT, SEISMIC_CONTROLS, T0
from wave_signals import read_observation, rectify, rms, study_window

RMS_MULTIPLE = 3
SEISMIC_SPACING_S = 8
PRESSURE_SPACING_S = 20
DIVS = ROOT / "data/seismic/MN.DIVS.mseed"


def save(name, header, data):
    write_table(name, header, data, digits=8)


def bins(x, f, seconds):
    """Median over sensors of the RMS in consecutive non-overlapping bins."""
    return np.median(rms(x.reshape(len(x), -1, f * seconds)), axis=0)


def inputs():
    """Original Divčibare BHZ and the 13 primary pressure channels with responses."""
    pressure = ROOT / "data/pressure"
    names = [f"CEEIN.RO.IZH{i}.--.BDF" for i in range(1, 5)]
    names += [f"R1.IBH{i}" for i in range(1, 7)] + [f"R1.IPH{i}" for i in range(1, 4)]
    paths = [DIVS.with_suffix("")] + [pressure / name for name in names]
    return sorted(Path(str(base) + ext) for base in paths for ext in (".mseed", ".xml"))


def divs_hour():
    """Unfiltered BHZ samples, sampling rate and start offset for the B′ checks."""
    ((sid, start, hz, raw),) = mseed_local.read_stream(DIVS)
    assert sid == "MN.DIVS..BHZ" and hz == 40
    rate = int(hz)
    hour, offset = study_window(raw, start, rate, 3600)
    return hour, rate, offset


def observations():
    """Return the pressure array stacks and the DIVS trace with its start offset."""
    traces, offsets, distances, rates = {}, {}, {}, {}
    for path in inputs():
        if path.suffix != ".mseed":
            continue
        is_divs = path == DIVS
        sid, data, rate, offset, ch, quality = read_observation(
            path, 3600 if is_divs else 6600, pressure=not is_divs
        )
        key = sid.split(".")[1]
        offsets[key] = offset
        rates[key] = rate
        distances[key] = distance(ch.findtext("Latitude"), ch.findtext("Longitude"))
        if is_divs:
            # The waveform sample rate disagrees with the metadata. Retain counts.
            assert sid == "MN.DIVS..BHZ" and rate == 40
            traces[key] = rectify(data, rate, "ground")
            continue

        traces[key] = rectify(data, rate, "wide", ch)
        if key.startswith("IZH"):
            assert quality["clock_locked_records"] == quality["records"]
            assert quality["timing_quality_min"] == 100

    groups = {}
    for code, count in [("IZH", 4), ("IBH", 6), ("IPH", 3)]:
        keys = [f"{code}{i + 1}" for i in range(count)]
        assert len({offsets[key] for key in keys}) == 1
        assert len({rates[key] for key in keys}) == 1
        stack = np.stack([traces[key] for key in keys])
        groups[code] = stack, rates[keys[0]], np.mean([distances[key] for key in keys])
    return groups, traces["DIVS"], offsets["DIVS"]


def correlation_peaks(cc, eligible, hz, spacing_s=SEISMIC_SPACING_S):
    """Find separated maxima. Figure S1 also ranks peaks without detection thresholds."""
    return signal.find_peaks(np.where(eligible, cc, -2), distance=spacing_s * hz)[0]


def detection_peaks(cc, level, eligible, hz, *, threshold, gate, spacing_s=SEISMIC_SPACING_S):
    """Apply both strict cutoffs before peak selection. Gate and level share units."""
    passing = eligible & (cc > threshold) & (level > gate)
    return correlation_peaks(cc, passing, hz, spacing_s)


def detect(traces, hz, start, nsec, off, seismic):
    """Average signed Pearson correlations across channels at each sample lag.

    start is the template start in CET seconds since midnight. off is the
    first sample's offset from T0. Candidate peaks must beat the strongest
    control match and three times the median background RMS.
    """
    n = hz * nsec
    j = round((start - T0 - off) * hz)
    template = traces[:, j : j + n].copy()
    template -= template.mean(axis=1, keepdims=True)

    def rolling_sum(values):
        sums = np.pad(np.cumsum(values, axis=1), ((0, 0), (1, 0)))
        return sums[:, n:] - sums[:, :-n]

    energy = rolling_sum(traces * traces)
    norm = np.sqrt(np.maximum(0, energy - rolling_sum(traces) ** 2 / n))
    product = np.array(
        [
            signal.fftconvolve(x, t[::-1], mode="valid")
            for x, t in zip(traces, template, strict=True)
        ]
    )
    template_norm = np.linalg.norm(template, axis=1, keepdims=True)
    cc = np.mean(product / (np.maximum(norm, 1.0e-12) * template_norm), axis=0)
    level = np.median(np.sqrt(energy / n), axis=0)
    lags = (np.arange(len(cc)) - j) / hz
    starts = off + np.arange(len(cc)) / hz
    # Require the entire window to fit. Exclude overlap with the template.
    early, late = SEISMIC_CONTROLS if seismic else PRESSURE_CONTROLS
    eligible = (starts >= early[0]) & (starts + nsec <= late[1]) & (abs(lags) >= nsec)
    control = eligible & ((starts + nsec <= early[1]) | (starts >= late[0]))
    threshold = cc[control].max()
    background = np.median(level[control])
    peaks = detection_peaks(
        cc,
        level,
        eligible,
        hz,
        threshold=threshold,
        gate=RMS_MULTIPLE * background,
        spacing_s=SEISMIC_SPACING_S if seismic else PRESSURE_SPACING_S,
    )
    # Re-evaluate selected peaks directly, without the FFT.
    for k in peaks:
        direct = np.mean([np.corrcoef(x[j : j + n], x[k : k + n])[0, 1] for x in traces])
        assert abs(direct - cc[k]) < 1.0e-6
    return dict(
        lags=lags,
        cc=cc,
        peaks=peaks,
        eligible=eligible,
        level=level / background,
        threshold=threshold,
        background=background,
        control_n=control.sum(),
    )


def compare(x, f, first, duration, expected, margin):
    """Maximize mean per-sensor Pearson correlation over signed sample shifts."""

    def normalized(a):
        a = a - a.mean(axis=-1, keepdims=True)
        return a / np.linalg.norm(a, axis=-1, keepdims=True)

    start = round(first * f)
    stop = start + duration * f
    shifts = np.arange(round((expected - margin) * f), round((expected + margin) * f) + 1)
    template = normalized(x[:, start:stop])
    scores = [
        np.mean(np.sum(template * normalized(x[:, start + j : stop + j]), axis=1)) for j in shifts
    ]
    index = np.argmax(scores)
    return shifts[index] / f, scores[index]
