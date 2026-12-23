"""Assemble Table 1 and the regional and Divčibare repeat measurements for Section S2."""

from datetime import timedelta
from itertools import product

from repeat_signals import segments
from result_tables import write_table
from study_inputs import EVENTS, event_times, table


def events():
    clock, elapsed = event_times()
    fits = {
        row["event"]: row
        for row in table("regional_fits")
        if row["selection"] == "nominal" and row["variant"] == "base"
    }
    yields = {row["event"]: row for row in table("yields/event_yields")}
    yield_fields = "percent_B_min percent_B_max TNT_min_t TNT_max_t percent_B TNT_t"
    compass = "N NNE NE ENE E ESE SE SSE S SSW SW WSW W WNW NW NNW".split()
    rows = []
    for event in EVENTS:
        key = event.replace("′", "prime")
        if event == "B":
            location = "Reference"
        elif event == "B′":
            location = "Near B (offset unresolved)"
        else:
            fit = fits[key]
            if event in ("C", "D"):
                # Only the east–west component is well resolved for this pair.
                direction = "W" if float(fit["east_m"]) < 0 else "E"
            else:
                direction = compass[round(float(fit["bearing_deg"]) / 22.5) % 16]
            location = f"{float(fit['distance_m']) / 1000:.2f} km {direction}"
            if event == "A":
                location += " (tentative)"
        time = str(timedelta(seconds=round(clock[event]))).zfill(8)
        status = "Likely" if event == "B′" else "Established"
        rows.append(
            [event, time, elapsed[event], status, location]
            + [yields[key][f] for f in yield_fields.split()]
        )
    write_table(
        "events",
        "event origin_CET elapsed_from_A_s status relative_to_B " + yield_fields,
        rows,
    )


def coincidences():
    rows = []
    peaks = table("seismic/public_peaks") + table("seismic/additional_peaks")
    groups = ("CR_MK", "regional_HHZ", "all_nine")
    for length in (8, 12, 16):
        accepted = [
            [
                r
                for r in peaks
                if r["set"] == group
                and int(r["template_s"]) == length
                and (r["low_Hz"], r["high_Hz"]) == ("5", "13")
                and float(r["correlation"]) > float(r["same_record_control_max"])
            ]
            for group in groups
        ]
        for match in product(*accepted):
            lags = [float(r["lag_s"]) for r in match]
            if max(lags) - min(lags) <= 1:
                rows.append([length, *lags, *[r["rank"] for r in match]])
    write_table(
        "coincidences",
        "template_s CR_MK_s regional_HHZ_s all_nine_s CR_MK_rank regional_HHZ_rank all_nine_rank",
        sorted(rows),
    )
    _, _, scale, r = segments()
    write_table(
        "repeat", "B_RMS_counts Bprime_RMS_counts ratio r", [[*scale, scale[1] / scale[0], r]]
    )


if __name__ == "__main__":
    events()
    coincidences()
