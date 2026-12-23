"""Conrad and Agigea timing-only screens and fourth Ploștina sensor comparison."""

from hashlib import sha256

import numpy as np
from scipy import signal

import arrays
import mseed_local
import wave_signals
from result_tables import write_table
from study_inputs import ROOT, T0_UTC

PRESSURE = ROOT / "data/pressure"


def write(name, columns, data):
    write_table("seismic/air_" + name, columns, data, digits=9)


def channel(path, qa):
    segments, qs = mseed_local.read_with_quality(path)
    sid, _, rate, _ = segments[0]
    fs = int(rate)
    assert fs == rate and rate in (20, 50)
    # Validate network, station and channel epochs.
    ch = wave_signals.channel(path.with_suffix(".xml"), sid)
    assert sid.startswith(path.stem + ".") and sid.endswith(".BDF")
    sens = ch.find("Response/InstrumentSensitivity")
    f0 = float(sens.findtext("Frequency"))
    gain = float(sens.findtext("Value"))
    unit = sens.findtext("InputUnits/Name").upper()
    xmlrate = float(ch.findtext("SampleRate"))
    assert unit == "PA" and gain > 0 and sens.findtext("OutputUnits/Name").upper() == "COUNTS"
    ratio = abs(wave_signals.transfer(ch, np.array([f0]))[0]) / gain
    llh = [float(ch.findtext(k)) for k in ["Latitude", "Longitude", "Elevation"]]
    raw = np.zeros(arrays.SPAN * fs, dtype=np.int32)
    seen = np.zeros(len(raw), dtype=int)
    for (name, t, hz, x), q in zip(segments, qs):
        assert name == sid and hz == rate and q["day0"] == "2026-12-12"
        assert q["xn_verified"] == q["records"] and not q["data_quality_or"]
        assert q["max_abs_step_us"] <= 2 and q["max_abs_drift_us"] <= 2
        i = round((t - T0_UTC) * fs)
        assert abs(i / fs - (t - T0_UTC)) <= 2.1e-6
        sl = slice(max(0, i), min(len(raw), i + len(x)))
        y = x[sl.start - i : sl.stop - i]
        assert not np.any((seen[sl] > 0) & (raw[sl] != y)), "Conflicting overlap"
        seen[sl] += 1
        raw[sl] = y
    assert np.all(seen > 0) and np.ptp(raw) > 0
    ok = abs(ratio - 1) < 0.001 and fs == xmlrate
    qa.append(
        [
            sid,
            len(raw),
            fs,
            xmlrate,
            len(segments),
            sum(q["records"] for q in qs),
            (seen - 1).sum(),
            sum(q["d0_mismatches"] for q in qs),
            max(q["max_abs_drift_us"] for q in qs),
            min(q["timing_quality_min"] for q in qs),
            unit,
            gain,
            f0,
            ratio,
            int(ok),
            *llh,
            sha256(raw.astype("<i4").tobytes()).hexdigest(),
        ]
    )
    return raw, ch, llh, fs, ok, segments


def screen(site, inputs, summary, rows, fixed):
    traces = []
    for raw, ch, _, fs, ok, _ in inputs:
        assert ok == (site == "IPH")
        traces.append(wave_signals.rectify(raw, fs, "wide", ch if ok else None))
    assert len({u[3] for u in inputs}) == 1
    xy, bearing, dist = arrays.geometry(np.array([u[2] for u in inputs]))
    filtered = arrays.band(np.array(traces), fs, (0.4, 0.5, 4, 5))
    hi = signal.resample(filtered, arrays.SPAN * arrays.HZ, axis=-1)
    t = np.arange(70, arrays.SPAN - 70 + 1, 2)
    fitted = arrays.fit(hi, xy, t, 20)
    ok = arrays.criteria(fitted, bearing, site)
    controls = arrays.controls(t, 20)
    level = fitted[:, arrays.MEDIAN_RMS]
    score = level / np.median(level[controls])
    summary.append(
        [
            site,
            len(traces),
            fs,
            bearing,
            dist / 1000,
            len(t),
            ok.sum(),
            controls.sum(),
            (ok & controls).sum(),
            score[ok & controls].max() if np.any(ok & controls) else "",
            score[ok].max() if ok.any() else "",
        ]
    )
    for k in np.where(ok)[0]:
        rows.append(
            [site, arrays.clock(t[k]), int(controls[k]), *fitted[k, arrays.WAVEFRONT], score[k]]
        )
    if site == "IPH":
        # Compare the three- and four-sensor fits at the same window centers.
        hypotheses = arrays.tested(site)
        target = np.array([t for _, _, t in hypotheses])
        for sensors in (3, 4):
            chosen = inputs[:sensors]
            geom, az, _ = arrays.geometry(np.array([v[2] for v in chosen]))
            fit = arrays.fit(hi[:sensors], geom, target, 20)
            passes = arrays.criteria(fit, az, site)
            for k, (g, _, ts) in enumerate(hypotheses):
                leave = []
                if sensors == 4:
                    for omit in range(sensors):
                        keep = np.arange(sensors) != omit
                        other = arrays.fit(hi[keep], geom[keep], target[k : k + 1], 20)
                        leave.append(arrays.criteria(other, az, site)[0])
                fixed.append(
                    [
                        sensors,
                        g,
                        arrays.clock(ts),
                        az,
                        *fit[k, arrays.WAVEFRONT_WITH_RMS],
                        int(passes[k]),
                        sum(leave) if leave else "",
                        len(leave),
                    ]
                )


def main():
    qa, summary, rows, fixed = [], [], [], []
    alt = channel(PRESSURE / "R1.IPH4.mseed", qa)
    fourth = channel(PRESSURE / "RO.IPH4.mseed", qa)
    assert len(alt[-1]) == len(fourth[-1]) == 1
    left, right = alt[-1][0], fourth[-1][0]
    assert (
        left[1:3] == right[1:3]
        and np.array_equal(left[3], right[3])
        and np.array_equal(alt[0], fourth[0])
    )
    print("Identical IPH4 counts including margins:", len(left[3]))
    for site, folder, net, nums in [
        ("IPH", PRESSURE, "R1", [1, 2, 3]),
        ("ICH", PRESSURE, "OE", [2, 3, 4]),
        ("IGH", PRESSURE, "RO", [1, 2, 3, 4]),
    ]:
        inputs = [channel(folder / f"{net}.{site}{i}.mseed", qa) for i in nums]
        if site == "IPH":
            inputs.append(fourth)
        screen(site, inputs, summary, rows, fixed)
    write(
        "channels",
        "seed_id n_samples measured_Hz XML_Hz segments records repeated_samples d0_mismatches "
        "max_drift_us min_timing_quality unit reported_gain reference_Hz stages_over_gain "
        "nominal_response_pass lat lon elevation_m counts_i32le_sha256",
        qa,
    )
    write(
        "controls",
        "site channels sample_Hz geometric_deg distance_km windows passing controls "
        "passing_controls max_passing_control_RMS_ratio max_passing_RMS_ratio",
        summary,
    )
    write(
        "passing",
        "site center_CET control fitted_deg trace_m_s residual_ms mean_peak_r RMS_over_control",
        rows,
    )
    write(
        "iph",
        "channels hypothesis center_CET geometric_deg fitted_deg trace_m_s residual_ms "
        "mean_peak_r median_RMS_Pa pass_test leave_one_pass leave_one_total",
        fixed,
    )


if __name__ == "__main__":
    main()
