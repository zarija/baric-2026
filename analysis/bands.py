"""Passband and masking checks at Divčibare for Section S2."""

from dataclasses import dataclass

import numpy as np
from scipy import signal

from derive import RMS_MULTIPLE, detect, detection_peaks, divs_hour, save
from study_inputs import T0, divs_pick, table
from wave_signals import butter_bandpass, rectify

# Filter type and passband limits (Hz). The original 1–9 Hz trace uses a cosine taper.
STUDY = (("cos", 1, 9), ("but", 2, 8), ("but", 5, 13))
CORNERS = ((1, 9), (1, 13), (5, 9), (5, 13))
REPEAT = 54  # Fixed offset in seconds on the Divčibare grid.


@dataclass(frozen=True)
class Template:
    """B window start in CET seconds and the sampling grid relative to T0."""

    start: float
    rate: int
    offset: float

    def index(self, lag):
        # Round the template index and the shift separately, as in the lag search.
        return round((self.start - T0 - self.offset) * self.rate) + round(lag * self.rate)

    def cut(self, trace, lag, duration=8):
        first = self.index(lag)
        return trace[first : first + duration * self.rate]

    def scan(self, trace, duration):
        return detect(trace[None, :], self.rate, self.start, duration, self.offset, seismic=True)


def prepare():
    """Read the original hour, B's RSZ pick, and lags from the 8 s search."""
    raw, rate, offset = divs_hour()
    pick = divs_pick()
    lags = {
        row["group"]: float(row["local_lag_s"])
        for row in table("group_windows")
        if row["station"] == "DIVS" and row["duration_s"] == "8"
    }
    assert lags["B"] == 0
    return raw.astype(float), Template(pick - 0.5, rate, offset), lags


def filtered(samples, rate, method, low, high):
    """Vary the two passband edges independently, holding transition widths fixed."""
    if method == "cos":
        corners = (0.65 if low == 1 else low - 1, low, high, high + 2)
        return rectify(samples, rate, corners)
    if method != "but":
        raise ValueError(f"Unknown filter {method}")
    return butter_bandpass(samples, rate, low, high)


def corr(x, y):
    return np.corrcoef(x, y)[0, 1]


def validate_scans(template, traces, lags):
    """Check the ±1 s peak search against station_templates, retaining r at fixed +54 s."""
    targets = {"A": lags["A"], "probe54": REPEAT, **{key: lags[key] for key in "CDE"}}
    expected = {
        (r["band_Hz"], int(r["duration_s"]), r["target"]): r
        for r in table("station_templates")
        if r["template"] == "B"
    }
    shifts = np.array(list(targets.values()))
    fixed = {}
    for key, trace in traces.items():
        _, low, high = key
        for duration in (8, 12, 16):
            scan = template.scan(trace, duration)
            peaks = []
            for name, lag in targets.items():
                centre = template.index(lag)
                left = centre - template.rate
                peak_at = left + np.argmax(scan["cc"][left : centre + template.rate + 1])
                ref = expected[f"{low}-{high}", duration, name]
                peak = scan["cc"][peak_at]
                assert abs(peak - float(ref["max_r_in_1s_either_side"])) < 1e-7
                assert abs(scan["threshold"] - float(ref["control_max"])) < 1e-7
                assert (peak_at in scan["peaks"]) == bool(int(ref["selected_with_gate"]))
                peaks.append(round(float(peak), 3))
            fixed[key, duration] = scan["cc"][template.index(REPEAT)]
            extra = [t for t in scan["lags"][scan["peaks"]] if min(abs(t - shifts)) > 1]
            print(
                low,
                high,
                duration,
                "peak r",
                *peaks,
                "fixed Bprime",
                round(float(fixed[key, duration]), 3),
                "extra",
                extra,
            )
    return fixed


def band_edges(raw, template, fixed):
    """Test the same frequency limits under both filter families."""
    edges = {}
    for method in ("cos", "but"):
        for low, high in CORNERS:
            trace = filtered(raw, template.rate, method, low, high)
            for duration in (8, 16):
                edges[method, low, high, duration] = corr(
                    template.cut(trace, 0, duration), template.cut(trace, REPEAT, duration)
                )
    for key in STUDY:
        for duration in (8, 16):
            r = fixed[key, duration]
            if (*key, duration) in edges:
                assert abs(r - edges[*key, duration]) < 1e-7
            else:
                edges[*key, duration] = r
    return [(*key, value) for key, value in edges.items()]


def injections(raw, template, a_lag, traces):
    """Insert the same unscaled A waveform before filtering. Keep the original thresholds."""
    rate = template.rate
    n = 8 * rate
    packet = signal.detrend(template.cut(raw, a_lag)) * signal.windows.tukey(
        n, 0.5 * rate / (n - 1)
    )
    # Non-overlapping trials. The last post-B placement ends before the B′ window.
    trials = []
    for key in (STUDY[0], STUDY[2]):
        baseline = template.scan(traces[key], 8)
        threshold = baseline["threshold"]
        gate = RMS_MULTIPLE * baseline["background"]
        for epoch, starts in [("quiet", range(-600, -560, 8)), ("coda", range(12, 52, 8))]:
            hits = []
            for delay in starts:
                start = template.index(delay)
                assert np.min(abs(baseline["peaks"] - start)) > rate / 2
                samples = raw.copy()
                samples[start : start + n] += packet
                scan = template.scan(filtered(samples, rate, *key), 8)
                counts = scan["level"] * scan["background"]
                found = detection_peaks(
                    scan["cc"], counts, scan["eligible"], rate, threshold=threshold, gate=gate
                )
                nearest = (found[np.argmin(abs(found - start))] - start) / rate
                recovered = abs(nearest) <= 0.5
                if recovered:
                    hits.append(delay)
                trials.append(
                    (
                        epoch,
                        delay,
                        key[1],
                        key[2],
                        threshold,
                        gate,
                        baseline["cc"][start],
                        scan["cc"][start],
                        counts[start],
                        nearest,
                        int(recovered),
                    )
                )
            print("A recovery", key, epoch, hits)
    return trials


def split(template, trace, lag, seconds=8, hann=False):
    """Parseval decomposition of the 1–9 Hz windows, using symmetric frequency bins."""

    def spectrum(t):
        data = template.cut(trace, t, seconds)
        weights = np.hanning(len(data)) if hann else np.ones(len(data))
        return np.fft.fft((data - np.average(data, weights=weights)) * weights)

    x, y = spectrum(0), spectrum(lag)
    freq = abs(np.fft.fftfreq(len(x), 1 / template.rate))
    low, shared = freq < 2, (freq >= 5) & (freq < 9)
    norm = np.linalg.norm

    def product(mask):
        return np.vdot(x[mask], y[mask]).real

    def band_corr(mask):
        return product(mask) / (norm(x[mask]) * norm(y[mask]))

    total = norm(x) * norm(y)
    r = product(low) / total + product(~low) / total
    if not hann:
        direct = corr(template.cut(trace, 0, seconds), template.cut(trace, lag, seconds))
        assert np.isclose(r, direct)
    return [
        100 * (norm(y[low]) / norm(y)) ** 2,
        norm(y[low]) / len(y),
        norm(y[shared]) / len(y),
        r,
        band_corr(~low),
        band_corr(shared),
    ]


def variance_rows(template, trace, lags):
    windows = {
        "A": lags["A"],
        "B": 0,
        "preceding": REPEAT - 8,
        "Bprime": REPEAT,
        "following": REPEAT + 8,
        **{k: lags[k] for k in "CDE"},
    }
    for duration in (8, 16):
        for hann in (False, True):
            taper = "Hann" if hann else "none"
            for name, lag in windows.items():
                stats = split(template, trace, lag, duration, hann)
                if (duration == 8 and not hann) or name == "Bprime":
                    print(
                        "window",
                        lag,
                        "length",
                        duration,
                        "taper",
                        taper,
                        "low %, low rms, shared rms, r, r_2+, r_shared",
                        np.round(stats, 3),
                    )
                yield (name, lag, duration, taper, *stats)


def main():
    raw, template, lags = prepare()
    traces = {key: filtered(raw, template.rate, *key) for key in STUDY}
    fixed = validate_scans(template, traces, lags)
    save(
        "divs_paired_injections",
        "period start_from_B_s low_Hz high_Hz control_max rms_threshold_counts "
        "r_before_at_start r_after_at_start rms_after_counts nearest_peak_error_s recovered",
        injections(raw, template, lags["A"], traces),
    )
    save(
        "divs_band_variance",
        "window start_from_B_s duration_s taper variance_below_2Hz_pct rms_below_2Hz_counts "
        "rms_5_to_9Hz_counts r_full r_2Hz_and_above r_5_to_9Hz",
        variance_rows(template, traces[STUDY[0]], lags),
    )
    save(
        "divs_band_edges",
        "filter low_Hz high_Hz duration_s r_fixed_54s",
        band_edges(raw, template, fixed),
    )

    # Check the sliding correlation against the directly extracted 8 s windows.
    for key, trace in traces.items():
        x, y = (template.cut(trace, lag) for lag in (0, REPEAT))
        assert abs(corr(x, y) - fixed[key, 8]) < 1.0e-7


if __name__ == "__main__":
    main()
