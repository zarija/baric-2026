"""Chronology, waveform matching, chart digitization, and timing checks (Sections S1–S3)."""

import numpy as np

import avala
import delays
import packets
import station_checks
from derive import compare, detect, observations, save
from history import build_chronology
from recovery import recovery
from study_inputs import CD_SEARCH_CENTER, SEARCH_CENTERS, T0, sec, table


def waveforms(records, origins, deltas, picks):
    """Scan each recording with B and then compare C and D directly."""
    data, ground, offset = records
    # Use the 40 Hz MiniSEED grid. The conflicting StationXML rate precludes calibration.
    divs = picks["B"]["MN.DIVS"]
    trials = {"DIVS": (ground[None, :], 40, divs - 0.5, 8, offset)}
    for key, stamp in [("IZH", "03:51:53"), ("IBH", "04:08:12"), ("IPH", "04:08:20")]:
        traces, rate, _ = data[key]
        trials[key] = (traces, rate, sec(stamp) - 25, 50, 0.0)
    peaks, control, checks, intervals = [], [], [], []
    scans = {}
    for label, (traces, rate, start, duration, off) in trials.items():
        seismic = label == "DIVS"
        scan = detect(traces, rate, start, duration, off, seismic)
        scans[label] = scan
        control.append((label, scan["control_n"], scan["threshold"], scan["background"]))
        detected = scan["lags"][scan["peaks"]]
        for k in scan["peaks"]:
            peaks.append((label, scan["lags"][k], scan["cc"][k], scan["level"][k]))
        if label == "IPH":
            continue
        # Check C against D directly after locating both with B.
        (lag_c,) = [lag for lag in detected if abs(lag - SEARCH_CENTERS["C"]) < 4]
        (lag_d,) = [lag for lag in detected if abs(lag - SEARCH_CENTERS["D"]) < 4]
        lengths = [4, 6, 8, 10, 12] if seismic else [30, 40, 50, 60, 70]
        for length in lengths:
            begin = start - T0 - off + lag_c + (0 if seismic else (duration - length) / 2)
            dt, r = compare(traces, rate, begin, length, CD_SEARCH_CENTER, 4)
            row = (label, length, lag_c, lag_d, lag_d - lag_c, dt, r)
            checks.append(row)
            # Table S1 uses the unrestricted B-template peaks selected above.
            # Retain the targeted C–D comparison separately at the same duration.
            if length == duration:
                intervals.append(row)
    save(
        "interval_check",
        "site seconds C_peak_s D_peak_s unrestricted_difference_s targeted_lag_s targeted_r",
        intervals,
    )
    save("waveform_peaks", "site lag_s r RMS_over_control", peaks)
    build_chronology(origins, deltas, picks, scans, trials)
    recovery(scans["DIVS"], trials["DIVS"])
    others = [x[1] for x in peaks if x[0] != "DIVS"] + [np.median(v) for v in deltas.values()]
    nearest = [(x[1], min(abs(x[1] - t) for t in others)) for x in peaks if x[0] == "DIVS"]
    save(
        "tolerance",
        "lag_DIVS_s closest_difference_s within_1s within_2s within_4s",
        [(v, e, *[int(e <= k) for k in [1, 2, 4]]) for v, e in nearest],
    )
    save("controls", "site overlapping_windows max_r median_RMS_native_units", control)
    save(
        "intermediate", "site duration_s C_lag_s D_lag_s D_minus_C_s direct_lag_s direct_r", checks
    )


def summarize_evidence():
    """Keep source timing, the template search and direction tests distinct."""
    chronology = table("chronology")
    station = {r["group"]: r for r in table("station_timing") if r["subset"] == "all"}
    nearby = {r["group"]: r for r in table("station_timing") if r["subset"] == "within_100km"}
    peaks = table("group_windows")
    packets = table("array_packets")
    for item in chronology:
        k = item["group"]
        stats = station.get(k, {})
        for field in ["bootstrap_2.5pct", "bootstrap_97.5pct"]:
            item[field + "_s"] = stats.get(field, "")
        for site in ["IZH", "IBH"]:
            item[site + "_B_template_lag_s"] = next(
                (
                    r["local_lag_s"]
                    for r in peaks
                    if r["station"] == site and r["group"] == k and int(r["duration_s"]) == 50
                ),
                "",
            )
        sites = []
        for site in ["IZH", "IBH", "IPH"]:
            main = [
                r
                for r in packets
                if r["site"] == site
                and r["primary"] == "1"
                and r["hypothesis"] == k
                and r["window"] != "review"
            ]
            if main and all(r["pass_test"] == "1" for r in main):
                sites.append(site)
        item["direction_test_passed"] = " ".join(sites)
        # Retain the all-station comparison and expose the manuscript selection.
        display = nearby[k] if k == "D" else stats
        for name in ["subset", "n", "median", "bootstrap_2.5pct", "bootstrap_97.5pct"]:
            item["paper_RSZ_" + name] = display.get(name, "")
    save("chronology", " ".join(chronology[0]), [row.values() for row in chronology])


def main():
    # Tables S1 and S2. Use one set of first arrivals and one copy of the records.
    picks, origins, deltas = station_checks.bulletins()
    records = observations()
    _, ground, offset = records
    waveforms(records, origins, deltas, picks)
    summarize_evidence()
    station_checks.sensitivity(picks["B"]["MN.DIVS"], ground, offset)

    # Figure 2 and the airwave check in Figure 3c.
    delays.main(records, picks, origins["B"], deltas)
    packets.main()
    avala.main(ground, T0 + offset, picks)


if __name__ == "__main__":
    main()
