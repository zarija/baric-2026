"""Barič, 12 December 2026. Compare fixed B templates with ten earlier nights.

No daily refitting or threshold training. UTC times in calculations start at 02:10 on each date.
The two settings and the lag come from the archived event-only comparison.
"""

import csv
import datetime as dt
from hashlib import sha256

import numpy as np
import public_check
from followup_records import picks, saved_requests, station_xml, stations
from scipy import signal

from study_inputs import REFERENCE_SPEED, REGIONAL_REPEAT
from wave_signals import butter_bandpass

EVENT_DIR = public_check.ROOT / "data/seismic"
CONTROLS = public_check.ROOT / "data/controls"
NIGHTS = [public_check.EVENT - dt.timedelta(days=i) for i in range(10, 0, -1)]
RULES = [(5, 13, 16), (1, 7, 12)]
FIXED = REGIONAL_REPEAT
(J,) = np.flatnonzero(public_check.LAGS == FIXED)
REGION = ["GE.PSZ", "MN.BLY", "MN.PDG"]
CR = ["CR.MK" + s for s in "13 18 25 32 40 45 47 50 59 61 62".split()]
GROUPS = {
    "CR_MK": CR,
    "regional_HHZ": REGION,
    "all_14": CR + REGION,
    "without_Ilok": [s for s in CR if s not in ("CR.MK25", "CR.MK32")],
}
SPAN = public_check.LAGS[-1] - public_check.LAGS[0]
assert SPAN == 2100 and len(public_check.LAGS) == 84001


def verify(folder):
    saved = set()
    for row in saved_requests(folder):
        data = (folder / row["file"]).read_bytes()
        assert row["file"] not in saved
        assert len(data) == int(row["bytes"]) and sha256(data).hexdigest() == row["sha256"]
        saved.add(row["file"])
    return saved


def metadata(site):
    raw = (CONTROLS / (site + ".control.xml")).read_bytes()
    ids = {}
    for code, sta in stations(station_xml(raw)):
        assert code == site
        for ch in sta.findall("{*}Channel"):
            sid = site + "." + ch.get("locationCode", "") + "." + ch.get("code")
            assert sid not in ids and ch.get("startDate")[:19] <= "2026-12-02T02:32:00"
            assert ch.get("endDate", "9999")[:19] >= public_check.END
            sens = ch.find("{*}Response/{*}InstrumentSensitivity")
            unit = sens.findtext("{*}InputUnits/{*}Name").upper()
            assert unit == ("M/S**2" if site in CR else "M/S")
            ids[sid] = float(ch.findtext("{*}SampleRate"))
    expected = ["HNE", "HNN", "HNZ"] if site in CR else ["HHZ"]
    assert ids == {site + ".." + k: (200 if site in CR else 100) for k in expected}
    return ids


def filtered(x, hz, rule):
    return butter_bandpass(x.astype(float), hz, *rule[:2])


def template(trace, start, rule):
    t, hz, y = trace
    i = round((start - t) * hz)
    pat = filtered(y, hz, rule)[i : i + round(rule[2] * hz)].copy()
    pat -= pat.mean()
    pat /= np.linalg.norm(pat)
    # Exact UTC of the first event template sample for this component.
    return (t + i / hz, hz, pat)


def curve(trace, ref, rule):
    t, hz, y = trace
    anchor, fs, pat = ref
    assert hz == fs
    n = len(pat)
    a = filtered(y, hz, rule)
    # Require real data for every lag plus generous filter margins.
    first = anchor + public_check.LAGS[0] - t
    last = t + len(a) / hz - (anchor + public_check.LAGS[-1] + n / hz)
    if min(first, last) < 60:
        raise ValueError("Insufficient filter margin")

    def sums(x):
        c = np.r_[0.0, np.cumsum(x)]
        return c[n:] - c[:-n]

    var = sums(a * a) - sums(a) ** 2 / n
    if not (np.min(var) > 0):
        raise ValueError("Check data variation")
    cc = signal.fftconvolve(a, pat[::-1], mode="valid") / np.sqrt(var)
    ticks = np.arange(len(cc)) / hz + (t - anchor)
    result = np.interp(public_check.LAGS, ticks, cc, left=np.nan, right=np.nan)
    assert np.all(np.isfinite(result)) and np.max(abs(result)) <= 1.000001
    # Independently check the strongest native lag and nearest candidate sample.
    for i in (cc.argmax(), round((anchor + FIXED - t) * hz)):
        assert abs(cc[i] - np.corrcoef(pat, a[i : i + n])[0, 1]) < 1e-5
    return result


def event():
    bulletin = picks()
    verify(EVENT_DIR)
    refs, meta = {}, {}
    scores = {rule: {} for rule in RULES}
    for site in CR + REGION:
        km, traces, _ = public_check.inspect(EVENT_DIR / (site + ".mseed"))
        start = (public_check.B + km / REFERENCE_SPEED if site in CR else bulletin[site]) - 0.5
        meta[site] = metadata(site)
        for rule in RULES:
            curves = []
            for sid in sorted(meta[site]):
                tr = traces[sid]
                ref = refs[sid, rule] = template(tr, start, rule)
                cc = curve(tr, ref, rule)
                orig = public_check.correlation(tr[2], tr[0], tr[1], start, *rule)
                assert np.allclose(cc, orig, rtol=0, atol=1e-6)
                curves.append(cc)
            scores[rule][site] = np.mean(curves, axis=0)
    # Confirm the starting comparison, including the archived event peaks.
    with (public_check.HERE / "public_targets.csv").open() as f:
        targets = {
            r["set"]: r
            for r in csv.DictReader(f)
            if r["candidate"] == "probe54"
            and (r["low_Hz"], r["high_Hz"], r["template_s"]) == ("5", "13", "16")
        }
    for g in ("CR_MK", "regional_HHZ", "without_Ilok"):
        value = np.mean([scores[RULES[0]][s][J] for s in GROUPS[g]])
        assert float(targets[g]["best_within_1s"]) == FIXED
        assert abs(value - float(targets[g]["correlation"])) < 1.0e-7
    return refs, meta, scores


def control(date, refs, meta, qc, seen):
    scores = {rule: {} for rule in RULES}
    for site, channels in meta.items():
        path = CONTROLS / f"{site}.control.{date}.mseed"
        segments = public_check.records(path, date)
        # The edges of a request may fall between transmitted records.
        traces = public_check.complete(
            segments, channels, public_check.LEFT + 60, public_check.RIGHT - 60
        )
        if set(traces) != set(channels) or len(segments) != len(channels):
            raise ValueError(f"Check coverage: {path.name}")
        for sid in sorted(channels):
            t, hz, y = traces[sid]
            anchor = refs[sid, RULES[0]][0]
            stop = t + len(y) / hz
            fingerprint = sha256(y.astype("<i4").tobytes()).hexdigest()
            if fingerprint in seen:
                raise ValueError("Reused stream")
            seen.add(fingerprint)
            qc.append(
                [
                    date,
                    sid,
                    hz,
                    len(y),
                    t - public_check.LEFT,
                    stop - public_check.RIGHT,
                    anchor,
                    anchor + public_check.LAGS[0] - t,
                    stop - (anchor + public_check.LAGS[-1] + 16),
                    fingerprint,
                ]
            )
        for rule in RULES:
            scores[rule][site] = np.mean(
                [curve(traces[s], refs[s, rule], rule) for s in sorted(channels)], axis=0
            )
    return scores


def group_means(scores):
    return {g: np.mean([scores[s] for s in members], axis=0) for g, members in GROUPS.items()}


def main():
    expected = {s + ".control.xml" for s in CR + REGION}
    expected.update(f"{s}.control.{date}.mseed" for s in CR + REGION for date in NIGHTS)
    assert verify(CONTROLS) == expected
    refs, meta, observed = event()
    target = {rule: group_means(observed[rule]) for rule in RULES}
    qc, seen, nightly, summary = [], set(), [], []
    per = {(rule, g): [] for rule in RULES for g in GROUPS}
    coincident = {rule: 0 for rule in RULES}
    for date in NIGHTS:
        scores = control(date, refs, meta, qc, seen)
        for rule in RULES:
            means = group_means(scores[rule])
            joint = (means["CR_MK"] >= target[rule]["CR_MK"][J]) & (
                means["regional_HHZ"] >= target[rule]["regional_HHZ"][J]
            )
            coincident[rule] += int(joint.any())
            for g, y in means.items():
                threshold = target[rule][g][J]
                k = np.argmax(y)
                per[rule, g].append(y[k])
                nightly.append(
                    [
                        date,
                        *rule,
                        g,
                        threshold,
                        y[J],
                        y[abs(public_check.LAGS - 54) <= 1].max(),
                        y[k],
                        public_check.LAGS[k],
                        int(y[k] >= threshold),
                        int(joint.any()),
                    ]
                )
        print(
            str(date),
            "full-scan maxima",
            [round(float(per[RULES[0], g][-1]), 4) for g in GROUPS],
            flush=True,
        )
    for rule in RULES:
        for g, members in GROUPS.items():
            peaks = np.array(per[rule, g])
            observed_curve = target[rule][g]
            threshold = observed_curve[J]
            # Within the event's late wave train, before the template could reach C.
            nearby = (
                (public_check.LAGS >= 20)
                & (public_check.LAGS <= 80)
                & (abs(public_check.LAGS - 54) > 1)
            )
            k = np.argmax(np.where(nearby, observed_curve, -np.inf))
            count = int((peaks >= threshold).sum())
            summary.append(
                [
                    *rule,
                    g,
                    len(members),
                    FIXED,
                    threshold,
                    peaks.max(),
                    NIGHTS[np.argmax(peaks)],
                    count,
                    len(peaks),
                    coincident[rule],
                    SPAN * len(peaks),
                    observed_curve[k],
                    public_check.LAGS[k],
                ]
            )
            print(
                g,
                rule,
                "signal",
                round(float(threshold), 5),
                "max",
                round(float(peaks.max()), 5),
                "nights matching",
                count,
                flush=True,
            )
    public_check.save(
        "control_channels",
        "date channel rate_Hz samples start_minus_request_s end_minus_request_s "
        "template_start_s_after_0210_UTC margin_before_scan_s margin_after_scan_s counts_sha256",
        qc,
    )
    h = "low_Hz high_Hz length_s group "
    public_check.save(
        "control_nights",
        "date "
        + h
        + "event_r control_fixed_r control_max_53_to_55_s control_max_r control_max_lag_s "
        "matches_event both_groups_match_same_lag",
        nightly,
    )
    public_check.save(
        "control_summary",
        h
        + "stations lag_s event_r max_control_r date_max matching_nights nights "
        "both_groups_nights exposure_s event_other_max_20_to_80s other_lag_s",
        summary,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled.")
    main()
