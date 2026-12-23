"""Measure the B′ correlations and extract the waveforms for Figure S1.

Scoring uses the 40 Hz Divčibare recording and the 25 ms regional lag grid.
Figure S1 uses one-second bins only for display.
"""

import numpy as np

from derive import correlation_peaks, detect
from derive import divs_hour as read_divs_hour
from study_inputs import T0, divs_pick
from wave_signals import butter_bandpass, rectify, rms


def divs_hour():
    """Select the same hour as Figure 2, then filter before cutting templates."""
    hour, hz, off = read_divs_hour()
    high = butter_bandpass(hour, hz, 5, 13)
    pick = divs_pick()
    scan = detect(high[None, :], hz, pick - 0.5, 16, off, True)
    return hour, high, hz, pick, off, scan


def segments():
    """Extract B and B′ with the same timing as the sliding search in Figure S1b."""
    _, high, hz, pick, off, scan = divs_hour()
    j = round((pick - 0.5 - T0 - off) * hz)
    z = np.stack([high[k : k + 16 * hz] for k in (j, j + 54 * hz)])
    z -= z.mean(axis=1, keepdims=True)
    scale = z.std(axis=1)
    z /= scale[:, None]
    r = np.mean(z[0] * z[1])
    assert z.shape == (2, 640)
    assert abs(r - scan["cc"][scan["lags"] == 54].item()) < 1e-8
    assert abs(r - 0.65115398) < 1e-6
    return np.arange(16 * hz) / hz, z, scale, r


def divs():
    """Obtain a one-second ground-motion envelope and the full correlation curve."""
    hour, _, hz, pick, off, scan = divs_hour()
    t, r = scan["lags"], scan["cc"]
    peaks = correlation_peaks(r, scan["eligible"], hz)
    top = peaks[np.argsort(-r[peaks])[:3]]
    assert list(t[top]) == [-191.125, 54.0, 647.5]
    assert abs(r[top[1]] - 0.65115398) < 1e-6 and abs(scan["threshold"] - 0.22844311) < 1e-6
    ground = rectify(hour, hz, "ground")
    counts = rms(ground.reshape(-1, hz))
    clock = np.arange(len(counts)) + 0.5 + T0 + off - pick
    return (clock, counts), (t, r, scan["threshold"])


def regional():
    """Average channels within each of the nine additional stations, then stations."""
    import additional_check
    import public_check

    scores, _ = additional_check.station_correlations([additional_check.PRIMARY])
    _, r = additional_check.station_stack(
        scores[additional_check.PRIMARY], additional_check.SETS["all_nine"]
    )
    t = public_check.LAGS
    eligible = np.isfinite(r) & (abs(t) >= 16)
    peaks = correlation_peaks(r, eligible, public_check.RATE)
    top = peaks[np.argsort(-r[peaks])[:3]]
    ctl = r[(t <= -240) | (t >= 900)].max()
    assert list(t[top]) == [-191.15, 647.5, additional_check.LAG]
    assert abs(ctl - 0.0846869) < 1e-6 and abs(r[top[2]] - 0.2355067) < 1e-6
    return t, r, ctl
