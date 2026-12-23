"""Pressure amplitudes for Section 4 and array periods for Figure S3 and Table S5.

Window centers in arrays.tested are seconds after 03:10 CET. Beam steering is
fitted to B and held fixed for later events. Peak selection is repeated when
the high-pass taper changes, keeping all original delays fixed.
"""

from pathlib import Path

import numpy as np
from output import save
from scipy import signal

import air_check
import arrays
import wave_signals
from study_inputs import PRESSURE_CONTROLS

PRESSURE = Path(__file__).resolve().parents[2] / "data/pressure"
WHITAKER_BAND = (0.08, 0.10, 3.0, 3.6)  # Stopband and passband corners in Hz.


def alternative_bands(site, baseline, fs, offset):
    """Both lower cutoffs require the raw counts, before the 0.15 Hz high pass."""
    extended, amplitudes = [], []
    for i, expected in enumerate(baseline, 1):
        (path,) = PRESSURE.glob(f"*.{site}{i}.*mseed")
        _, x, hz, off, ch, _ = wave_signals.read_observation(path, arrays.SPAN, pressure=True)
        assert hz == fs and abs(off - offset) < 1e-6
        np.testing.assert_allclose(wave_signals.rectify(x, fs, "wide", ch), expected, atol=1e-10)
        extended.append(wave_signals.rectify(x, fs, "extended", ch))
        if site == "IZH":
            amplitudes.append(wave_signals.rectify(x, fs, WHITAKER_BAND, ch))
    return np.stack(extended), np.stack(amplitudes) if amplitudes else None


def pressure_shares(traces, fs, offset):
    """Section 4 cross-check for A–E. B′ has no separate pressure measurement."""
    rows = {}
    for event, packet, center in arrays.tested("IZH"):
        start = round((center - offset - 10) * fs)
        window = traces[:, start : start + 20 * fs]
        assert window.shape == (4, 20 * fs)
        row = rows.setdefault(event, dict(event=event))
        row[f"{packet}_CET"] = arrays.clock(center)
        # Measure each sensor separately before comparing the two arrivals.
        row[f"{packet}_pa"] = np.median(np.ptp(window, axis=1))

    for row in rows.values():
        row["stronger"] = "late" if row["late_pa"] > row["early_pa"] else "early"
    for choice in ("stronger", "early"):
        # At common range and propagation, P is proportional to W^0.68
        # (Whitaker, 1995). Use the same selection rule for B as for A, C–E.
        p = {}
        for event, row in rows.items():
            packet = row["stronger"] if choice == "stronger" else "early"
            p[event] = row[f"{packet}_pa"]
        ratios = {event: (value / p["B"]) ** (1 / 0.68) for event, value in p.items()}
        total = sum(ratios.values())
        for event, row in rows.items():
            row[f"{choice}_W_X_B"] = ratios[event]
            row[f"{choice}_fraction"] = ratios[event] / total
    save("pressure_shares", list(rows.values()))


def inputs():
    for site, wide, coords, fs, off in arrays.read_inputs(arrays.ROOT):
        if site not in ("IZH", "IBH", "IPH"):
            continue
        yield site, wide, coords, fs, off
        if site == "IPH":
            # The RO record supplies IPH4 with the appropriate response.
            # Do not add the duplicate R1 recording of this sensor.
            raw, ch, llh, hz, ok, _ = air_check.channel(PRESSURE / "RO.IPH4.mseed", [])
            assert ok and fs == hz and off == 0
            fourth = wave_signals.rectify(raw, fs, "wide", ch)
            yield "IPHplus", np.vstack((wide, fourth)), np.vstack((coords, llh)), fs, off
            break


def period(x, fs, center, width, shift=0, positive=False):
    """Twice the interval between the zero crossings bracketing the peak."""
    start = round((center + shift - width / 2) * fs)
    n = round(width * fs)
    y = x[start : start + n]
    k = int(np.argmax(y if positive else abs(y)))
    pad = 6 * fs
    w = x[start - pad : start + n + pad]
    crossings = np.flatnonzero(np.diff(np.signbit(w)))
    j = np.searchsorted(crossings, k + pad)
    if not 0 < j < len(crossings):
        raise ValueError("No bracketing zero crossings within the 6 s margins")
    edges = crossings[j - 1 : j + 1]
    times = edges + w[edges] / (w[edges] - w[edges + 1])
    return dict(
        peak_s=(start + k) / fs - center,
        signed_pa=y[k],
        abs_pa=abs(y[k]),
        T_interp_s=2 * (times[1] - times[0]) / fs,
    )


def centers(site):
    """Window labels and centers for the comparisons in Section S4."""
    for event, kind, t in arrays.tested(site[:3]):
        if event not in ("B", "C", "D", "E") or kind == "review":
            continue
        if (site == "IBH" and event == "D") or (site == "IPHplus" and event != "B"):
            continue
        yield event, kind if site == "IZH" else "fixed", t


def directions(site, wide, fs, xy, bearing, off, packets, rows):
    """Use detection-band slowness for alignment. Test the low band separately."""
    targets = [(kind, t) for event, kind, t in packets if event == "B"]
    duration = 10 if site == "IZH" else 20
    edges = (0.8, 1, 5, 6) if site == "IZH" else (0.4, 0.5, 4, 5)
    steering = {}
    for name, band in (("detection", edges), ("low", (0.10, 0.15, 0.60, 0.80))):
        filtered = arrays.band(wide, fs, band)
        y = signal.resample(filtered, arrays.SPAN * arrays.HZ, axis=-1)
        fits = arrays.fit(y, xy, np.array([t for kind, t in targets]) - off, duration)
        passed = arrays.criteria(fits, bearing, site[:3])
        for (kind, t), fit, ok in zip(targets, fits, passed):
            if name == "detection":
                steering[kind] = fit[arrays.SLOWNESS]
            rows.append(
                dict(
                    site=site,
                    target=kind,
                    CET=arrays.clock(t),
                    seconds=duration,
                    band=name,
                    bearing_deg=bearing,
                    apparent_deg=fit[arrays.BEARING_DEG],
                    trace_m_s=fit[arrays.TRACE_M_S],
                    residual_ms=fit[arrays.RESIDUAL_MS],
                    mean_pair_r=fit[arrays.MEAN_PEAK_R],
                    nominal_cut=int(ok),
                )
            )
    return steering


def overlap(beam, fs, off, packets, kind, site, rows):
    """Normalize by the largest absolute excursion over both 24-min controls."""
    background = max(abs(beam[start * fs : stop * fs]).max() for start, stop in PRESSURE_CONTROLS)
    for event, packet, t in packets:
        if packet != kind:
            continue
        first = min(time for ev, _, time in packets if ev == event)
        # Previous windows precede the first arrival, including for the late beam.
        before = [period(beam, fs, first - off, 10, dt)["abs_pa"] for dt in (-40, -30, -20)]
        peak = period(beam, fs, t - off, 20)
        rows.append(
            dict(
                site=site,
                event=event,
                packet=kind,
                center_CET=arrays.clock(t),
                first_center_CET=arrays.clock(first),
                background_pa=background,
                peak_20s_pa=peak["abs_pa"],
                peak_over_background=peak["abs_pa"] / background,
                minus40_over_background=before[0] / background,
                minus30_over_background=before[1] / background,
                minus20_over_background=before[2] / background,
                period_s=peak["T_interp_s"],
            )
        )


def main():
    picks, fits, levels = [], [], []
    periods = {}
    for site, wide, coords, fs, off in inputs():
        xy, bearing, _ = arrays.geometry(coords)
        packets = list(centers(site))
        steering = directions(site, wide, fs, xy, bearing, off, packets, fits)
        extended = None
        if site != "IPHplus":
            extended, amplitudes = alternative_bands(site, wide, fs, off)
            if site == "IZH":
                pressure_shares(amplitudes, fs, off)
        for kind, slow in steering.items():
            beam = arrays.beam(wide, fs, xy, slow)
            if extended is not None:
                lower = arrays.beam(extended, fs, xy, slow)
                overlap(beam, fs, off, packets, kind, site, levels)
            for event, packet, t in packets:
                if packet != kind or not (event == "B" or (site == "IZH" and event == "D")):
                    continue

                def record(x, width, method="response", shift=0, omitted="none"):
                    measurement = period(
                        x, fs, t - off, width, shift, method == "extended_positive"
                    )
                    picks.append(
                        dict(
                            site=site,
                            event=event,
                            packet=kind,
                            center_CET=arrays.clock(t),
                            method=method,
                            width_s=width,
                            shift_s=shift,
                            sensor="beam",
                            omitted=omitted,
                            **measurement,
                        )
                    )
                    if not shift and omitted == "none":
                        periods[site, event, kind, width, method] = measurement["T_interp_s"]

                for width in (10, 16, 20) if site == "IZH" else (20, 40):
                    record(beam, width)
                    if extended is not None and event == "B":
                        record(lower, width, "extended")
                if site == "IBH":
                    # Select the positive swing instead of the new negative extremum.
                    record(lower, 40, "extended_positive")
                if site == "IZH" and kind == "early" and event == "B":
                    record(beam, 20, shift=-2)
                if site == "IZH" and kind == "late":
                    for j in range(len(wide)):
                        keep = np.arange(len(wide)) != j
                        subset = arrays.beam(wide[keep], fs, xy[keep], slow)
                        record(subset, 20, method="omit_sensor", omitted=f"IZH{j + 1}")
    save("pressure_picks", picks)
    save("pressure_directions", fits)
    save("pressure_overlap", levels)
    return periods
