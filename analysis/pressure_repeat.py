"""Sensitivity of the IZH array scan to recorded packets at B + 54 s.

Use A's early packet and the late packets of A through E. The amplitude
reference for each packet type is the median of the four channel RMS
values after tapering A's 10 s block. Multiply all four channels of a
template by one scalar to preserve their relative amplitudes and delays.
The original record could contain a signal. Zero fractions for different
late templates repeat the same unaltered data. Windows and shifts overlap.
"""

from contextlib import closing

import numpy as np
from scipy import signal

import arrays
from result_tables import write_table
from wave_signals import rms


def trials():
    with closing(arrays.read_inputs(arrays.ROOT)) as data:
        site, wide, loc, fs, offset = next(row for row in data if row[0] == "IZH")
    if offset != 0:
        raise ValueError("IZH data must start on the scan grid")
    xy, bearing, _ = arrays.geometry(loc)
    filtered = arrays.band(wide, fs, (0.8, 1, 5, 6))
    high = signal.resample(filtered, arrays.SPAN * arrays.HZ, axis=-1)
    times = {(g, k): t for g, k, t in arrays.tested(site)}
    # Test three overlapping 6 s windows in each tapered 10 s block.
    n = 10 * arrays.HZ
    taper = signal.windows.tukey(n, 2 * arrays.HZ / (n - 1))
    centers = np.array([3.0, 5.0, 7.0])

    def block(t):
        i = round((t - 5) * arrays.HZ)
        return high[:, i : i + n]

    for packet, event in [("early", "A")] + [("late", e) for e in "ABCDE"]:
        source = times[event, packet]
        original = block(source) * taper
        source_level = np.median(rms(original))
        reference = np.median(rms(block(times["A", packet]) * taper))
        if not (np.isfinite(source_level) and source_level > 0):
            raise ValueError(f"Invalid IZH template amplitude for {event} {packet}")
        template = original * (reference / source_level)
        # A passing template in isolation need not pass in the recorded coda.
        alone = arrays.criteria(arrays.fit(template, xy, centers, 6), bearing, site).any()
        for shift in (-4, -2, 0, 2, 4):
            target = times["B", packet] + 54 + shift
            record = block(target)
            for fraction in (0, 0.25, 0.5, 1, 2):
                injected = fraction * template
                result = arrays.fit(record + injected, xy, centers, 6)
                passed = arrays.criteria(result, bearing, site)
                yield (
                    packet,
                    arrays.clock(source),
                    shift,
                    arrays.clock(target),
                    fraction,
                    np.median(rms(record)),
                    np.median(rms(injected)),
                    *result[1, arrays.WAVEFRONT_WITH_RMS],
                    *map(int, passed),
                    int(passed.any()),
                    event,
                    source_level,
                    int(alone),
                )


if __name__ == "__main__":
    write_table(
        "pressure_repeat",
        "packet source_CET shift_s target_CET fraction_A record_RMS_Pa "
        "injected_RMS_Pa center_bearing_deg center_trace_m_s center_residual_ms "
        "center_mean_r center_RMS_Pa pass_minus2 pass_center pass_plus2 pass_any "
        "template_event source_RMS_Pa template_pass_any",
        trials(),
        digits=6,
    )
