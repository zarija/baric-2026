"""Section S2. Test whether the initial Divčibare search recovers injected signals.

Add one tapered copy of A or D at a time to the filtered recording. Keep
B's template and both thresholds fixed at their pre-injection values.
"""

from typing import NamedTuple

import numpy as np
from scipy import signal

from derive import RMS_MULTIPLE, detect, detection_peaks, save
from study_inputs import EARLY_CONTROL, SEARCH_CENTERS, T0, clock
from wave_signals import rms


class Trial(NamedTuple):
    correlation: float
    level: float
    error_s: float
    recovered: bool
    ungated: bool


def injection_cases(y, scan, hz, b, n):
    """Place nonoverlapping copies in quiet data, after B and between D and E."""
    hits = scan["peaks"]
    lags = scan["lags"][hits]
    positions = {}
    for event in "ACDE":
        errors = abs(lags - SEARCH_CENTERS[event])
        if not len(errors) or min(errors) > 4:
            raise ValueError(f"Missing {event} in the initial Divčibare search")
        positions[event] = hits[np.argmin(errors)]
    a, c, d, e = (positions[event] for event in "ACDE")
    assert a < b < c < d < e
    periods = [
        ("control", EARLY_CONTROL[0] * hz, 180),
        ("after_B", b + 12 * hz, 10),
        ("D_to_E", d + 12 * hz, 50),
    ]
    assert periods[1][1] + 10 * n < c and periods[2][1] + 50 * n < e
    target = rms(y[a : a + n])
    for shape, hit, phase in [("A", a, 0), ("A", a, 4), ("D", d, 0)]:
        source = y[hit : hit + n]
        # Taper the first and last 0.25 s and normalize both shapes to A's RMS.
        packet = (source - source.mean()) * signal.windows.tukey(n, 2 * 0.25 * hz / (n - 1))
        packet *= target / rms(packet)
        scales = (0.0, 0.5, 1.0, 2.0) if phase == 0 and shape == "A" else (1.0,)
        for name, start, blocks in periods:
            if phase:
                start += phase * hz
                blocks -= 1
            for scale in scales:
                yield (name, shape, phase), scale, start, blocks, scale * packet, scale * target


def injected_scan(y, scan, at, packet, template):
    """Update only the correlation windows that overlap this injection."""
    n = len(template)
    first = at - n + 1
    z = y[first : at + 2 * n - 1].copy()
    z[n - 1 : 2 * n - 1] += packet
    sums = np.cumsum(np.r_[0.0, z])
    sq = np.cumsum(np.r_[0.0, z * z])
    energy = sq[n:] - sq[:-n]
    centered = energy - (sums[n:] - sums[:-n]) ** 2 / n
    loc = slice(first, at + n)
    score, level = scan["cc"].copy(), scan["level"].copy()
    score[loc] = np.correlate(z, template, mode="valid") / np.sqrt(centered)
    level[loc] = np.sqrt(energy / n) / scan["background"]
    assert np.isclose(score[at], np.corrcoef(template, z[n - 1 : 2 * n - 1])[0, 1])
    return score, level


def run_trials(record, scan, template, start, blocks, packet, scale):
    """Score the same injection with and without the RMS gate, allowing 0.5 s error."""
    x, hz, t, duration, offset = record
    n = len(template)

    def peaks(score, level, gate):
        return detection_peaks(
            score, level, scan["eligible"], hz, threshold=scan["threshold"], gate=gate
        )

    for q in range(blocks):
        at = start + q * n
        score, level = injected_scan(x[0], scan, at, packet, template)
        ungated = np.any(abs(peaks(score, level, 0) - at) <= 0.5 * hz)
        picked = peaks(score, level, RMS_MULTIPLE)
        if scale == 0:
            assert np.array_equal(picked, scan["peaks"])
        if q == 0 and scale == 1:
            # Verify the local update against a complete new correlation scan.
            v = x.copy()
            v[0, at : at + n] += packet
            check = detect(v, hz, t, duration, offset, True)
            fixed = check["level"] * check["background"] / scan["background"]
            assert np.array_equal(peaks(check["cc"], fixed, RMS_MULTIPLE), picked)
        delta = (picked - at) / hz
        closest = delta[np.argmin(abs(delta))]
        yield Trial(score[at], level[at], closest, abs(closest) <= 0.5, ungated)


def gate_summary(scan, trials, recovered):
    """Compare threshold crossings and summarize scores at the injection times."""
    correlations = [trial.correlation for trial in trials]
    levels = [trial.level for trial in trials]
    return (
        len(trials),
        sum(t.ungated for t in trials),
        recovered,
        scan["threshold"],
        RMS_MULTIPLE * scan["background"],
        min(correlations),
        np.median(correlations),
        max(correlations),
        min(levels),
        np.median(levels),
        max(levels),
    )


def recovery(scan, record):
    """Use one set of trials for all three recovery tables."""
    x, hz, t, duration, offset = record
    assert x.shape == (1, 3600 * 40) and duration == 8 and hz == 40
    n = duration * hz
    b = round((t - T0 - offset) * hz)
    ref = x[0, b : b + n]
    template = ref - ref.mean()
    template /= np.linalg.norm(template)
    baseline = detection_peaks(
        scan["cc"],
        scan["level"],
        scan["eligible"],
        hz,
        threshold=scan["threshold"],
        gate=RMS_MULTIPLE,
    )
    assert np.array_equal(baseline, scan["peaks"])

    def time(sample):
        return clock(T0 + offset + sample / hz)

    counts, details, gates = [], [], []
    cases = injection_cases(x[0], scan, hz, b, n)
    for placement, scale, start, blocks, packet, amplitude in cases:
        key = (*placement, scale)
        trials = list(run_trials(record, scan, template, start, blocks, packet, scale))
        recovered = sum(trial.recovered for trial in trials)
        counts.append((*key, amplitude, blocks, recovered, time(start), time(start + blocks * n)))
        gates.append((*key, *gate_summary(scan, trials, recovered)))
        for q, trial in enumerate(trials):
            at = start + q * n
            details.append(
                (
                    *key,
                    q + 1,
                    time(at),
                    rms(x[0, at : at + n]),
                    amplitude,
                    trial.correlation,
                    trial.error_s,
                    int(trial.recovered),
                )
            )
    save(
        "recovery_gate",
        "period shape grid_shift_s A_scale trials recovered_no_gate "
        "recovered_with_gate r_limit gate_RMS_counts min_r median_r max_r "
        "min_RMS_over_control median_RMS_over_control max_RMS_over_control",
        gates,
    )
    save(
        "recovery",
        "period shape grid_shift_s A_scale injected_RMS_counts trials recovered begin_CET end_CET",
        counts,
    )
    save(
        "recovery_trials",
        "period shape grid_shift_s A_scale index start_CET preexisting_RMS_counts "
        "injected_RMS_counts r_at_start nearest_peak_error_s recovered",
        details,
    )
