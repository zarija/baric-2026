"""Search the first 14 regional seismograms for repeats of event B (Section S2).

Each station supplies its own B template. We predict the arrival at the 11 Croatian
stations and use RSZ picks at the other three. The search around +54 s measures the
lag tested on ten earlier nights and at nine additional stations. The background
in the event recordings alone cannot establish a false alarm rate.
"""

import datetime as dt
import re
from hashlib import sha256

import numpy as np
from followup_records import (
    EVENT,
    complete,
    picks,
    records,
    saved_digests,
    station_xml,
    stations,
)
from scipy import signal

from result_tables import write_table
from site_geometry import distance
from study_inputs import B_AFTER_T0, DIVS_LAGS, REFERENCE_SPEED, ROOT
from study_inputs import REGIONAL_END as END
from study_inputs import REGIONAL_START as START
from wave_signals import butter_bandpass

HERE = ROOT / "results/seismic"


# Times of all traces are relative to 02:10 UTC. Use the paper's fixed B origin.
B = B_AFTER_T0
LEFT = 22 * 60
RIGHT = 63 * 60
RATE = 40
LAGS = np.arange(-360 * RATE, 1740 * RATE + 1) / RATE
# Preserve the search order, including the initial whole-second probe.
TARGETS = {
    event: 54.0 if event == "probe54" else DIVS_LAGS[event]
    for event in ("A", "probe54", "C", "D", "E")
}
RULES = [(1, 7, 12), (1, 9, 8), (5, 13, 16), (1, 7, 16), (5, 13, 12), (5, 13, 8)]


def save(file, names, table):
    write_table(file, names, table, digits=7, directory=HERE)


def inspect(path):
    site = path.stem
    raw = path.with_suffix(".xml").read_bytes()
    doc = station_xml(raw, "Check metadata")
    channels, units, gains = {}, {}, {}

    def utc(t):
        return dt.datetime.fromisoformat(t.replace("Z", "+00:00")).replace(tzinfo=None)

    for code, st in stations(doc):
        if code != site:
            continue
        lat, lon = (float(st.findtext("{*}" + k)) for k in ("Latitude", "Longitude"))
        km = distance(lat, lon)
        label = st.findtext("{*}Site/{*}Name")
        for ch in st.findall("{*}Channel"):
            sid = ".".join([site, ch.get("locationCode", ""), ch.get("code")])
            if (
                utc(ch.get("startDate")) > utc(START)
                or ch.get("endDate")
                and utc(ch.get("endDate")) < utc(END)
            ):
                continue
            response = ch.find("{*}Response/{*}InstrumentSensitivity")
            if response is None:
                continue
            gains[sid] = float(response.findtext("{*}Value"))
            units[sid] = response.findtext("{*}InputUnits/{*}Name")
            channels[sid] = 0 if sid in channels else float(ch.findtext("{*}SampleRate"))
    segments = records(path, EVENT)
    eligible = complete(segments, channels, LEFT, RIGHT)
    detail = []
    for sid, x, hz, y in segments:
        detail.append(
            [
                site,
                label,
                km,
                sid,
                hz,
                channels.get(sid, ""),
                len(y),
                x - LEFT,
                x + len(y) / hz - RIGHT,
                int(y.min()),
                int(y.max()),
                gains.get(sid, ""),
                units.get(sid, ""),
                int(sid in eligible),
            ]
        )
    return km, eligible, detail


def correlation(data, origin, rate, start, low, high, duration):
    # Filtering before any resampling. Normalize each component in every window.
    a = butter_bandpass(data.astype(float), rate, low, high)
    n, i = round(duration * rate), round((start - origin) * rate)
    pattern = a[i : i + n].copy()
    pattern -= pattern.mean()

    def sums(x):
        c = np.r_[0, np.cumsum(x)]
        return c[n:] - c[:-n]

    norm = np.sqrt(np.maximum(0, sums(a * a) - sums(a) ** 2 / n))
    cc = signal.fftconvolve(a, pattern[::-1], mode="valid") / np.maximum(
        1e-14, norm * np.linalg.norm(pattern)
    )
    # Confirm selected positive-lag values by direct Pearson correlation on native samples.
    for sec in (54.0, 102.85, 225.45, 647.5):
        j = i + round(rate * sec)
        if abs(np.corrcoef(a[i : i + n], a[j : j + n])[0, 1] - cc[j]) > 1.0e-5:
            raise ValueError("Check normalization of the correlation")
    if abs(cc[i] - 1) > 1.0e-5:
        raise ValueError("Check self correlation")
    return np.interp(LAGS, (np.arange(cc.size) - i) / rate, cc, left=np.nan, right=np.nan)


def screen(group, members, scores, parameters, summary, peaks):
    """Score fixed targets and skip the full peak search when peaks is None."""
    low, high, dtpl = parameters
    matrix = np.array([scores[s] for s in members])
    stack = np.mean(matrix, axis=0)
    # Fixed comparison intervals relative to the B template, in the same recording.
    # Before A and after E. These are descriptive comparisons, with dependent lags.
    background = ((LAGS <= -240) | (LAGS >= 900)) & np.isfinite(stack)
    ctl = np.max(stack[background])
    common = [group, len(members), low, high, dtpl]
    for title, target in TARGETS.items():
        close = np.flatnonzero(abs(LAGS - target) <= 1)
        i = close[np.argmax(stack[close])]
        at = matrix[:, i]
        omit = (at.sum() - at) / (len(members) - 1) if len(members) > 1 else at
        summary.append(
            common
            + [
                title,
                target,
                LAGS[i],
                stack[i],
                ctl,
                np.count_nonzero(at > 0),
                min(omit),
                max(omit),
            ]
        )
    if peaks is None:
        return
    ids = signal.find_peaks(
        np.where(np.isfinite(stack) & (abs(LAGS) >= dtpl), stack, -2), distance=8 * RATE
    )[0]
    for j, i in enumerate(sorted(ids, key=lambda k: -stack[k])[:12], 1):
        peaks.append(common + [j, LAGS[i], stack[i], ctl, int(np.sum(matrix[:, i] > 0))])


def main():
    bulletin = picks()
    all_scores = {key: {} for key in RULES}
    detail, rejected = [], []
    d = ROOT / "data/seismic"
    saved = saved_digests(d)
    for name in sorted(saved):
        if not name.endswith(".mseed"):
            continue
        path = d / name
        name = path.stem
        meta = path.with_suffix(".xml")
        if not meta.exists():
            rejected.append([name, "No response available"])
            continue
        if any(sha256(p.read_bytes()).hexdigest() != saved[p.name] for p in (path, meta)):
            raise ValueError("Check SHA256 for " + name)
        try:
            km, eligible, rows = inspect(path)
        except (ValueError, NotImplementedError, IndexError) as e:
            rejected.append([name, str(e)])
            continue
        detail.extend(rows)
        if name in all_scores[RULES[0]]:
            raise ValueError("Duplicate station " + name)
        if name in {"MN.PDG", "MN.BLY", "GE.PSZ"}:
            # One high-rate vertical per station. Retain the 20 Hz BHZ as metadata only.
            ids = [sid for sid in eligible if sid.endswith(".HHZ") and eligible[sid][1] == 100]
            if len(ids) != 1:
                rejected.append([name, "Need one complete high rate vertical channel"])
                continue
            start = bulletin[name] - 0.5
        elif name.startswith("CR.MK"):
            ids = [sid for sid in eligible if re.fullmatch(r"CR\.MK\d+\.[^.]*\.HN[ENZ]", sid)]
            if (
                len(ids) != 3
                or {sid[-1] for sid in ids} != set("ENZ")
                or any(eligible[sid][1] != 200 for sid in ids)
            ):
                rejected.append([name, "Need three complete 200 Hz HN components"])
                continue
            start = B + km / REFERENCE_SPEED - 0.5
        else:
            continue
        for rule in RULES:
            cc = []
            for sid in ids:
                origin, hz, data = eligible[sid]
                cc.append(correlation(data, origin, hz, start, *rule))
            all_scores[rule][name] = np.mean(cc, axis=0)
    save(
        "public_channels",
        "station site_name km channel sample_Hz metadata_Hz samples start_minus_request_s "
        "end_minus_request_s min_counts max_counts sensitivity input_units continuous",
        detail,
    )
    if rejected or len(all_scores[RULES[0]]) != 14:
        raise ValueError(f"Expected 14 stations, rejected {rejected}")
    summary, peaks = [], []
    for rule, scores in all_scores.items():
        if len(scores) < 2:
            raise ValueError("No Croatian group")
        mk = sorted(s for s in scores if s.startswith("CR.MK"))
        sets = {"CR_MK": mk}
        # Both Ilok sites are very close. Check sensitivity to excluding both.
        rest = sorted(set(mk) - {"CR.MK25", "CR.MK32"})
        if len(rest) >= 2:
            sets["without_Ilok"] = rest
        vertical = sorted(s for s in scores if not s.startswith("CR.MK"))
        if vertical:
            sets["regional_HHZ"] = vertical
        for g, members in sets.items():
            screen(g, members, scores, rule, summary, peaks)
        for s in scores:
            screen(s, [s], scores, rule, summary, None)
    header = "set stations low_Hz high_Hz template_s "
    save(
        "public_targets",
        header
        + "candidate lag_requested_s best_within_1s correlation same_record_control_max "
        "positive_stations omit_min_r omit_max_r",
        summary,
    )
    save(
        "public_peaks",
        header + "rank lag_s correlation same_record_control_max positive_stations",
        peaks,
    )


if __name__ == "__main__":
    main()
