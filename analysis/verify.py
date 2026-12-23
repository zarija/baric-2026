"""Independent checks against values printed in the manuscript and supplement.
Requires only Python's standard library. Run from the Makefile.
"""

import argparse
import csv
import hashlib
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EVENT_FIELDS = (
    "event origin_CET elapsed_from_A_s status relative_to_B "
    "percent_B_min percent_B_max TNT_min_t TNT_max_t percent_B TNT_t"
)
FIT_FIELDS = (
    "event selection variant n dt_s east_m north_m distance_m bearing_deg "
    "rms_ms sites loo_same_ms loo_free_ms loo_improved"
)
# Published CSVs, data rows (excluding the header), and columns in publication order.
PUBLISHED_TABLES = (
    ("events.csv", 6, EVENT_FIELDS),
    (
        "stations.csv",
        54,
        "station place country kind latitude longitude distance_km bearing_deg sample_Hz picks",
    ),
    ("regional_fits.csv", 574, FIT_FIELDS),
    ("regional_sensitivity.csv", 577, FIT_FIELDS + " stage lags_s rho_time_east east_m_per_ms"),
    (
        "regional_stations.csv",
        720,
        "event site lat lon km bearing_deg selection bands lag_s included residual_ms reason",
    ),
    (
        "yields/pressure_overlap.csv",
        15,
        "site event packet center_CET first_center_CET background_pa peak_20s_pa "
        "peak_over_background minus40_over_background minus30_over_background "
        "minus20_over_background period_s",
    ),
)
FIGURES = ("receivers", "chronology", "locations", "repeat", "positions", "pulse-comparison")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def inputs(*, bundled_only=False):
    files = read(ROOT / "inputs.csv")
    seen = set()
    checked = 0
    for r in files:
        path = ROOT / r["path"]
        check(
            path.resolve().is_relative_to(ROOT / "data") and path not in seen,
            f"Unexpected path {path}",
        )
        seen.add(path)
        if bundled_only and r["delivery"] != "git":
            continue
        if r["delivery"] == "local-chart" and path.suffix == ".gif" and not path.exists():
            continue
        if r["delivery"] == "provider" and not path.exists():
            raise ValueError(f"Missing {r['path']}. Run make fetch first.")
        check(
            path.is_file() and path.stat().st_size == int(r["bytes"]),
            f"Missing or incomplete {path}",
        )
        check(
            hashlib.sha256(path.read_bytes()).hexdigest() == r["sha256"],
            f"Checksum failed for {path}",
        )
        checked += 1
    check(len(seen) == 286, "Check input manifest")
    if bundled_only:
        check(checked == 66, "Check bundled input count")
        print(f"Verified {checked} bundled inputs (SHA-256).")
    else:
        check(checked >= 279, "Check required input count")
        print(
            f"Verified {checked} files (SHA-256), including {checked - 279} optional daily charts."
        )


def rows(name, **criteria):
    return [
        r
        for r in read(ROOT / "results" / (name + ".csv"))
        if all(r[k] == str(v) for k, v in criteria.items())
    ]


def one(name, **criteria):
    matches = rows(name, **criteria)
    check(len(matches) == 1, f"{name} expected one row for {criteria}, found {len(matches)}")
    return matches[0]


def near(row, key, expected, tol):
    check(
        math.isclose(float(row[key]), expected, abs_tol=tol, rel_tol=0),
        f"{key} expected {expected} within {tol}, got {row[key]}",
    )


def results():
    verify_published_tables()
    check(
        (ROOT / "results/avala_origins.csv").exists(),
        "Run make verify to build the full results first.",
    )
    verify_event_table()
    verify_timing_targets()
    verify_chronology()
    verify_repeat()
    verify_atmosphere()
    verify_locations()
    verify_yields()
    verify_figures()
    print(
        f"Checked {len(PUBLISHED_TABLES)} published tables, Table 1 values, timing, waveform, "
        f"array, location and yield results, and {len(FIGURES)} figure files."
    )


def verify_published_tables():
    for name, count, fields in PUBLISHED_TABLES:
        path = ROOT / "results" / name
        check(path.is_file(), f"Missing results/{name}. Run make verify to rebuild.")
        try:
            with path.open(encoding="utf8", newline="") as f:
                reader = csv.reader(f, strict=True)
                header = next(reader, [])
                data = list(reader)
        except (csv.Error, UnicodeError) as exc:
            raise ValueError(f"Cannot read results/{name}: {exc}") from exc
        check(header == fields.split(), f"Unexpected columns in results/{name}. Expected {fields}")
        check(len(data) == count, f"results/{name} expected {count} rows, found {len(data)}")
        for line, row in enumerate(data, 2):
            check(
                len(row) == len(header),
                f"results/{name} row {line} expected {len(header)} fields, found {len(row)}",
            )


def verify_event_table():
    # The last two columns are the medians printed in Table 1. Keep checking
    # the preceding range columns for readers who use the sensitivity tests.
    expected = [
        ("A", "03:37:27", 0, "Established", "0.10 km NNE (tentative)", 2, 3, 6, 10, 3, 8),
        ("B", "03:40:38", 191, "Established", "Reference", 100, 100, 240, 320, 100, 300),
        ("B′", "03:41:32", 245, "Likely", "Near B (offset unresolved)", 2, 4, 5, 13, 3, 8),
        ("C", "03:42:21", 294, "Established", "0.56 km W", 6, 9, 14, 28, 7, 20),
        ("D", "03:44:23", 417, "Established", "0.50 km W", 4, 8, 10, 26, 6, 20),
        ("E", "03:51:25", 839, "Established", "0.16 km NE", 13, 15, 30, 47, 14, 40),
    ]
    fields = EVENT_FIELDS.split()
    found = rows("events")
    check(len(found) == len(expected), "Table 1 event count")
    for event, ref in zip(found, expected):
        check(len(fields) == len(ref), "Table 1 reference width")
        for field, value in zip(fields, ref):
            check(
                event[field] == str(value),
                f"Table 1 {ref[0]} {field} expected {value}, got {event[field]}",
            )


def verify_timing_targets():
    """Check fixed analysis windows against the measurements that motivated them."""
    if __package__:
        from . import study_inputs
    else:
        import study_inputs

    origin = one("origins", group="B", speed_km_s=5.79)
    near(origin, "seconds_after_midnight_CET", study_inputs.T0 + study_inputs.B_AFTER_T0, 0.05)

    def iph_center(event):
        packet = one("array_packets", site="IPH", primary=1, hypothesis=event)
        return study_inputs.sec(packet["center_CET"])

    center_b = iph_center("B")
    for event in "ABCDE":
        measurement = one("chronology", group=event)
        near(measurement, "offset_s", study_inputs.DIVS_LAGS[event], 0.0005)
        source = "paper_RSZ_median" if event in "ADE" else "offset_s"
        near(measurement, source, study_inputs.CELERITY_LAGS[event], 0.0005)
        # The packet table displays the window center to the nearest tenth.
        check(
            abs(iph_center(event) - center_b - study_inputs.IPH_WINDOW_LAGS[event]) <= 0.051,
            f"IPH window center for {event}",
        )

    for group in ("CR_MK", "regional_HHZ"):
        peak = one(
            "seismic/public_targets",
            set=group,
            low_Hz=5,
            high_Hz=13,
            template_s=16,
            candidate="probe54",
        )
        near(peak, "best_within_1s", study_inputs.REGIONAL_REPEAT, 0.0005)


def verify_chronology():
    check(len(rows("stations")) == 54, "Station inventory")
    check(
        len(rows("stations", kind="initial")) == 14
        and len(rows("stations", kind="additional")) == 9,
        "Regional station counts",
    )
    near(one("avala_origins", source="RSZ", model="free"), "speed_km_s", 5.845, 0.0005)
    near(
        one("avala_origins", source="RSZ", model="median", speed_km_s=5.79),
        "seconds_past_0340_CET",
        37.7,
        0.05,
    )
    near(one("origins", group="B", speed_km_s=5.79), "n", 7, 0)
    near(one("avala_air"), "n", 5, 0)
    near(one("avala_air"), "speed_m_s", 329, 0.5)
    near(one("avala_air"), "rms_s", 3.6, 0.05)
    for e, lag, delay in zip(
        "ABCDE", (-191.15, 0, 102.875, 225.475, 647.5), (57.1, 57.1, 59.0, 57.1, 55.2)
    ):
        near(one("chronology", group=e), "offset_s", lag, 0.0005)
        near(one("avala_pairs", group=e), "late_minus_rise_s", delay, 0.051)
    for event, delay in zip("ABCDE", (186, 185, 185, 185, 187)):
        near(one("divs_pairs", event=event), "delay_s", delay, 0.5)
    # Table S1 subtracts independent B-template lags, before the targeted C–D fit.
    for site, seconds in (("DIVS", 122.600), ("IZH", 122.50), ("IBH", 122.52)):
        near(one("interval_check", site=site), "unrestricted_difference_s", seconds, 0.0005)
    pairs = rows("avala_pairs")
    columns = " ".join(r[key] for r in pairs for key in ("first_col", "late_col"))
    for radius in range(4, 9):
        trial = one("avala_sensitivity", row=159, cutoff_px=20, radius_cols=radius)
        check(trial["columns"] == columns, f"Avala peak selection, radius {radius}")


def verify_repeat():
    for width in (8, 12, 16):
        hits = rows("coincidences", template_s=width)
        check(len(hits) == 3, f"Regional coincidences with {width} s templates")
        for r, t in zip(hits, (-191.15, 53.975, 647.5)):
            for group in ("CR_MK", "regional_HHZ", "all_nine"):
                near(r, group + "_s", t, 0.0251)
                if t == 53.975:
                    check(r[group + "_rank"] == "3", "B′ rank")
    for method, low, high, correlation in (("cos", 1, 9, 0.10), ("but", 5, 13, 0.65)):
        band = one("divs_band_edges", filter=method, low_Hz=low, high_Hz=high, duration_s=16)
        near(band, "r_fixed_54s", correlation, 0.005)
    repeat = one("repeat")
    for key, x, tol in (
        ("r", 0.651, 0.0005),
        ("B_RMS_counts", 2575, 0.5),
        ("Bprime_RMS_counts", 203, 0.5),
    ):
        near(repeat, key, x, tol)
    for period, n, found in (("control", 180, 180), ("after_B", 10, 0), ("D_to_E", 50, 47)):
        trial = one("recovery", period=period, shape="A", grid_shift_s=0, A_scale="1.0")
        near(trial, "trials", n, 0)
        near(trial, "recovered", found, 0)
    gate = one("recovery_gate", period="after_B", shape="A", grid_shift_s=0, A_scale="1.0")
    near(gate, "trials", 10, 0)
    near(gate, "recovered_no_gate", 0, 0)
    near(gate, "recovered_with_gate", 0, 0)
    for low, high, found in ((1, 9, 0), (5, 13, 3)):
        tests = rows("divs_paired_injections", period="coda", low_Hz=low, high_Hz=high)
        check(
            len(tests) == 5 and sum(int(r["recovered"]) for r in tests) == found,
            f"Section S2 pre-filter injections at {low}–{high} Hz",
        )
    for group in ("CR_MK", "regional_HHZ", "all_14"):
        row = one("seismic/control_summary", group=group, low_Hz=5, high_Hz=13, length_s=16)
        check(row["nights"] == "10" and row["matching_nights"] == "0", "Background nights")
        if group == "all_14":
            near(row, "event_r", 0.245, 0.0005)
            near(row, "max_control_r", 0.076, 0.0005)
    additional = one(
        "seismic/additional_fixed", set="all_nine", low_Hz=5, high_Hz=13, template_s=16
    )
    near(additional, "r", 0.236, 0.0005)
    near(additional, "background_max", 0.085, 0.0005)
    near(additional, "positive_stations", 7, 0)


def verify_atmosphere():
    gfs = rows("atmosphere")
    check(len(gfs) == 41, "GFS levels")
    near(max(gfs, key=lambda r: float(r["IZH_effective_m_s"])), "IZH_effective_m_s", 448, 0.5)
    check(all(333 <= float(r["AVAS_effective_m_s"]) < 339 for r in gfs[:4]), "Near-surface GFS")
    packet = one("array_controls", site="IZH", seconds=6, tolerance_deg=12, low_Hz=1, high_Hz=5)
    check((packet["controls"], packet["passing_controls"]) == ("1436", "4"), "Pressure background")
    for site, window, celerity, speed in [
        ("IZH", "early", 327, 402),
        ("IZH", "late", 316, 363),
        ("IBH", "template", 305, 348),
        ("IPH", "template", 311, 381),
    ]:
        fit = one("array_packets", site=site, hypothesis="B", window=window, primary=1)
        near(fit, "pass_test", 1, 0)
        near(fit, "conditional_path_m_s", celerity, 0.5)
        near(fit, "trace_m_s", speed, 0.5)
    for event, passes in (("C", 7528), ("D", 8325)):
        layout = one("izh_geometry_rounding", event=event, packet="late")
        near(layout, "draws", 10000, 0)
        near(layout, "within_12deg", passes, 1)
    for packet, low, high in (("early", 388, 417), ("late", 350, 377)):
        layout = one("izh_geometry_rounding", event="B", packet=packet)
        near(layout, "trace_p05_m_s", low, 0.5)
        near(layout, "trace_p95_m_s", high, 0.5)
    # D at Bucovina matches the waveform but fails the array test (Table S1).
    near(one("array_packets", site="IBH", hypothesis="D", primary=1), "pass_test", 0, 0)


def verify_locations():
    strict = rows("regional_stations", event="Bprime", selection="all40", included=1)
    lags = [float(r["lag_s"]) for r in strict]
    check(
        len(lags) == 5 and round(1000 * (max(lags) - min(lags))) == 26,
        "B′ interval spread at the five stations with r ≥ 0.40",
    )
    # Table S3. D-C uses paired observations at the seven common stations.
    for event, n, distance, rms, low, high in [
        ("A", 9, 96, 3.2, 78, 125),
        ("Bprime", 6, 100, 1.0, 94, 119),
        ("C", 16, 558, 14.1, 533, 571),
        ("D", 9, 495, 13.4, 446, 642),
        ("E", 19, 164, 4.9, 161, 169),
        ("D-C", 7, 124, 4.4, 99, 166),
    ]:
        fit = one("regional_fits", event=event, selection="nominal", variant="base")
        near(fit, "distance_m", distance, 0.5)
        near(fit, "n", n, 0)
        near(fit, "rms_ms", rms, 0.05)
        omitted = [
            round(float(r["distance_m"]))
            for r in rows("regional_fits", event=event, selection="nominal")
            if r["variant"].startswith("omit_")
        ]
        check(
            len(omitted) == n and (min(omitted), max(omitted)) == (low, high),
            f"Table S3 station omissions for {event}",
        )
    for stage, distance in (
        ("common_reference", 341),
        ("common_variant", 321),
        ("restore_MDVR", 554),
    ):
        fit = one(
            "regional_sensitivity", event="C", selection="nominal", variant="drop_2_8", stage=stage
        )
        near(fit, "distance_m", distance, 0.5)
    bands = [
        r
        for r in rows("regional_sensitivity", event="D-C", selection="nominal", stage="variant")
        if r["variant"].startswith("drop_")
    ]
    check(
        len(bands) == 4 and sum(float(r["east_m"]) < 0 for r in bands) == 2,
        "C–D order across single-band omissions",
    )
    for event, distance in (("C", 527), ("D", 477)):
        constant = one("regional_fits", event=event, selection="nominal", variant="constant_6")
        near(constant, "distance_m", distance, 0.5)
    near(one("regional_chart_check"), "contrast_s", 2.857, 0.0005)
    check(len(rows("airwave_check")) == 56, "Airwave projections")
    projection = one(
        "airwave_check", selection="nominal", speed_m_s=340, array_speed_m_s=340, site="IZH"
    )
    near(projection, "rms_s", 0.294, 0.0005)
    near(projection, "common_s", 0.56, 0.005)

    # Regression checks specific to these data. The shifts do not measure
    # statistical location uncertainty.
    tests = rows("regional_precision")
    check(len(tests) == 174, "Regional precision comparison count")
    reference = rows("regional_precision", selection="nominal", variant="base")
    check(
        len(reference) == 6 and all(float(r["shift_m"]) < 0.2 for r in reference),
        "Check the nominal location fits at full precision",
    )
    changed = [r for r in tests if r["removed_sites"] or r["added_sites"]]
    short = one("regional_precision", event="C", selection="all40", variant="short")
    check(
        changed == [short]
        and short["removed_sites"] == "CR.MK45"
        and (short["paper_n"], short["full_n"]) == ("8", "7"),
        "Check the borderline station selection for C",
    )
    nominal = one("regional_precision", event="C", selection="nominal", variant="short")
    for field in ("paper_distance_m", "full_distance_m"):
        near(nominal, field, 787, 0.5)

    fit = one("packet_fits", measure="log", event="CD", free_intercept=1)
    near(fit, "apparent_m", 611, 0.5)
    near(fit, "direction_deg", 272, 0.5)
    near(fit, "constant_s", 0.440, 0.0005)


def verify_yields():
    # Section 4. Pressure amplitudes use only events with two measured arrivals.
    pressure = rows("yields/pressure_shares")
    check([r["event"] for r in pressure] == list("ABCDE"), "Gura Zlata yield events")
    for r in pressure:
        check(
            float(r["late_pa"]) > float(r["early_pa"]) > 0 and r["stronger"] == "late",
            f"Stronger pressure arrival for {r['event']}",
        )
    b = one("yields/pressure_shares", event="B")
    near(b, "early_pa", 16.305, 0.0005)
    near(b, "late_pa", 29.214, 0.0005)
    for choice, fraction in (("stronger", 0.72445), ("early", 0.64582)):
        near(b, f"{choice}_W_X_B", 1.0, 0)
        near(b, f"{choice}_fraction", fraction, 0.000005)
        total = sum(float(r[f"{choice}_fraction"]) for r in pressure)
        check(abs(total - 1) < 3e-9, f"Pressure yield fractions for {choice} arrivals")

    for packet, width, period, tons in [
        ("early", 10, 3.88, 324),
        ("early", 20, 2.84, 235),
        ("late", 20, 3.44, 284),
    ]:
        r = one(
            "yields/pressure_comparisons", method="response", IZH_packet=packet, IZH_width_s=width
        )
        near(r, "IZH_s", period, 0.005)
        near(r, "W_S_t", tons, 0.5)
    estimates = rows("yields/relative_scenarios")
    shares = [round(100 * float(r["B_fraction"])) for r in estimates]
    check((min(shares), max(shares)) == (62, 87), "B's share across scaling exponents")
    for method, share, without, bulletin_d in (("projection", 78, 80, 69), ("rms", 72, 74, 66)):
        r = one("yields/relative_scenarios", metric=method, beta=1.229504679)
        near(r, "B_fraction", share / 100, 0.005)
        near(r, "without_Bprime_B_fraction", without / 100, 0.005)
        near(r, "bulletin_D_B_fraction", bulletin_d / 100, 0.005)
    for omit, ratio in (("none", 0.21), ("RO.MDVR SJ.VRSS", 0.14)):
        near(one("yields/relative_exclusions", omit=omit), "W_D_B", ratio, 0.005)


def verify_figures():
    for name in FIGURES:
        path = ROOT / "figures" / (name + ".pdf")
        pdf = path.read_bytes()
        check(pdf.startswith(b"%PDF-") and pdf.rstrip().endswith(b"%%EOF"), f"Invalid PDF {name}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", action="store_true", help="check all analysis inputs")
    p.add_argument("--results", action="store_true", help="check the full build")
    p.add_argument(
        "--bundled", action="store_true", help="check only distributed inputs and tables"
    )
    args = p.parse_args()
    if args.bundled:
        if args.inputs or args.results:
            p.error("use --bundled by itself")
        inputs(bundled_only=True)
        verify_published_tables()
        verify_event_table()
        print(f"Checked {len(PUBLISHED_TABLES)} bundled tables and Table 1 values.")
        return
    if args.inputs or not args.results:
        inputs()
    if args.results or not args.inputs:
        results()


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, csv.Error) as exc:
        raise SystemExit(str(exc)) from None
