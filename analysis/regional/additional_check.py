"""Replication at the nine additional stations, excluding DIVS.

Use settings selected at the initial 14 stations. Test +53.975 s without
moving the target, then show the full lag search separately.
"""

import csv
import datetime as dt

import numpy as np
import public_check
from followup_records import picks as bulletin_picks
from followup_records import EVENT, saved_requests, verified_bytes

from study_inputs import REFERENCE_SPEED, REGIONAL_REPEAT, T0_UTC

RUN = public_check.ROOT / "data/additional"
# Prior 5–13 Hz candidate from the first two groups of receivers.
LAG = REGIONAL_REPEAT
PRIMARY = (5, 13, 16)  # Lower and upper frequency (Hz), template length (s).
RULES = (PRIMARY, (1, 7, 12), (5, 13, 8), (5, 13, 12))
# Use three acceleration components at CR sites, with vertical velocity
# where no HN exists. Elsewhere use high-rate vertical velocity (EHZ at TIM).
CODES = {
    "CR.CR21": "HHZ",
    "CR.CR34": "HNE HNN HNZ",
    "CR.MK05": "HNE HNN HNZ",
    "CR.MK17": "HNE HNN HNZ",
    "CR.MK58": "HNE HNN HNZ",
    "HU.AMBH": "HHZ",
    "HU.MORH": "HHZ",
    "RO.MDVR": "HHZ",
    "RO.TIM": "EHZ",
}
SETS = {
    "all_nine": list(CODES),
    "Croatia": [s for s in CODES if s.startswith("CR.")],
    "Hungary_Romania": [s for s in CODES if not s.startswith("CR.")],
}


def template_starts(bulletin):
    """Use the earliest P pick for B at each non-Croatian station."""
    times = dict(bulletin)
    picks = {}
    start = dt.datetime.combine(EVENT, dt.time()) + dt.timedelta(seconds=T0_UTC)
    # EMSC event 2103299 (12 Dec 2026), phase table transcribed 15 Dec.
    # https://www.emsc-csem.org/Earthquake_information/earthquake_data.php?id=2103299
    with (public_check.ROOT / "data/seismic/emsc_phases.csv").open() as f:
        for row in csv.DictReader(f):
            site = row["network"] + "." + row["station"]
            if row["group"] == "B" and row["phase"].startswith("P") and row["T_flag"] == "T":
                t = dt.datetime.fromisoformat(row["pick_utc"])
                sec = (t - start).total_seconds()
                picks[site] = min(sec, picks.get(site, np.inf))
    for site in SETS["Hungary_Romania"]:
        if site not in times:
            times[site] = picks[site]
    return times


def station_correlations(rules):
    """Average components within each station for each requested filter and duration."""
    for row in saved_requests(RUN):
        verified_bytes(RUN, row)
    bulletin = bulletin_picks()
    starts = template_starts(bulletin)
    detail, scores = [], {rule: {} for rule in rules}
    for site, codes in CODES.items():
        km, traces, rows = public_check.inspect(RUN / (site + ".mseed"))
        ids = [site + ".." + code for code in codes.split()]
        if site.startswith("CR."):
            arrival, method = public_check.B + km / REFERENCE_SPEED, "geometry"
        else:
            arrival = starts[site]
            method = "RSZ" if site in bulletin else "EMSC"
        start = arrival - 0.5
        for row in rows:
            detail.append(row + [int(row[3] in ids), method, start])
        for rule in scores:
            curves = []
            for sid in ids:
                origin, hz, data = traces[sid]
                if hz not in (100, 200):
                    raise ValueError(sid)
                curves.append(public_check.correlation(data, origin, hz, start, *rule))
            scores[rule][site] = np.mean(curves, axis=0)
    return scores, detail


def station_stack(curves, members):
    """Give each station equal weight regardless of component count."""
    matrix = np.asarray([curves[site] for site in members])
    return matrix, matrix.mean(axis=0)


def main():
    scores, detail = station_correlations(RULES)
    public_check.save(
        "additional_channels",
        "station name km channel Hz metadata_Hz samples first_minus_start_s end_minus_stop_s "
        "min max sensitivity units continuous used method template_s_after_0210_UTC",
        detail,
    )
    fixed, peaks, targets = [], [], []
    j = np.flatnonzero(public_check.LAGS == LAG).item()
    for rule, curves in scores.items():
        for name, members in list(SETS.items()) + [(s, [s]) for s in CODES]:
            public_check.screen(
                name, members, curves, rule, targets, peaks if name in SETS else None
            )
            matrix, mean = station_stack(curves, members)
            at_lag = matrix[:, j]
            # Maximum in the same recording after removing the template
            # overlap and 1 s margins around the five preselected lags.
            outside = np.isfinite(mean) & (abs(public_check.LAGS) >= rule[2])
            for lag in public_check.TARGETS.values():
                outside &= abs(public_check.LAGS - lag) > 1.0
            k = np.argmax(np.where(outside, mean, -np.inf))
            ctl = (public_check.LAGS <= -240) | (public_check.LAGS >= 900)
            omit = (at_lag.sum() - at_lag) / (len(members) - 1) if len(members) > 1 else at_lag
            fixed.append(
                [
                    name,
                    len(members),
                    *rule,
                    LAG,
                    mean[j],
                    np.count_nonzero(at_lag > 0),
                    np.max(mean[ctl]),
                    mean[k],
                    public_check.LAGS[k],
                    min(omit),
                    max(omit),
                ]
            )
    header = "set stations low_Hz high_Hz template_s "
    public_check.save(
        "additional_fixed",
        header
        + "fixed_s r positive_stations background_max max_outside_targets outside_lag_s "
        "omit_min_r omit_max_r",
        fixed,
    )
    public_check.save(
        "additional_peaks",
        header + "rank lag_s correlation same_record_control_max positive_stations",
        peaks,
    )
    public_check.save(
        "additional_targets",
        header
        + "candidate lag_requested_s best_within_1s correlation same_record_control_max "
        "positive_stations omit_min_r omit_max_r",
        targets,
    )


if __name__ == "__main__":
    main()
