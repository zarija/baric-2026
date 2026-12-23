"""Construct the event chronology and rerun the two strongest records with a different template."""

import numpy as np

from derive import detect, save
from study_inputs import SEARCH_CENTERS, T0, clock
from wave_signals import rms


def build_chronology(origin, deltas, picks, scans, trials):
    seq = "ABCDE"
    direct = origin["B"]
    ground = sorted([scans["DIVS"]["lags"][i] for i in scans["DIVS"]["peaks"]] + [0.0])
    # Keep all the peaks in waveform_peaks.csv. Only label peaks close to
    # the archived groups when making the cross-station comparison.
    anchors = [
        float(np.median(deltas["A"])),
        0.0,
        SEARCH_CENTERS["C"],  # C has no bulletin pick.
        float(np.median(deltas["D"])),
        float(np.median(deltas["E"])),
    ]
    ground = [min(ground, key=lambda t: abs(t - a)) for a in anchors]
    if any(abs(x - y) > 4 for x, y in zip(ground, anchors)):
        raise ValueError(
            "One or more reference groups no longer resolve. Reassess group assignments."
        )
    offset = dict(zip(seq, ground))
    paired = {k: float(np.median(deltas[k])) for k in deltas}
    lagmap = {}
    levels = []
    relative = {}
    checked = []
    for st in ["DIVS", "IZH", "IBH"]:
        x, fs, t, L, eps = trials[st]
        start = round((t - T0 - eps) * fs)
        d = scans[st]
        lagmap[st] = {"B": 0.0}
        for lag in d["lags"][d["peaks"]]:
            match = [k for k, v in zip(seq, ground) if abs(lag - v) <= 4]
            if not match:
                continue
            (k,) = match
            assert k not in lagmap[st]
            lagmap[st][k] = lag
        relative[st] = {}
        for n in [6, 8, 10, 12] if st == "DIVS" else [40, 50, 60]:
            j = start + (0 if st == "DIVS" else (L - n) * fs // 2)

            def value(z):
                y = x[:, z : z + n * fs]
                assert y.shape[1] == n * fs
                return np.median(rms(y))

            ref = value(j)
            for k in seq:
                if k not in lagmap[st]:
                    continue
                lag = lagmap[st][k]
                val = value(j + round(lag * fs))
                levels.append([st, k, lag, n, "counts" if st == "DIVS" else "Pa", val, val / ref])
                if n == L:
                    (loc,) = np.flatnonzero(d["lags"] == lag)
                    assert np.isclose(d["level"][loc] * d["background"], val)
                    relative[st][k] = val / ref
        if st == "IBH":
            continue
        # Use the E pick at DIVS and the bulletin-predicted pressure window at IZH.
        et = picks["E"]["MN.DIVS"] - 0.5 if st == "DIVS" else t + paired["E"]
        shift = (round((et - T0 - eps) * fs) - start) / fs
        alt = detect(x, fs, et, L, eps, st == "DIVS")
        for i in alt["peaks"]:
            lag = alt["lags"][i] + shift
            near = [k for k, a in zip(seq, ground) if abs(a - lag) <= 4]
            checked.append(
                [
                    st,
                    shift,
                    lag,
                    near[0] if near else "",
                    alt["cc"][i],
                    alt["threshold"],
                    alt["level"][i],
                ]
            )
    items = []
    for k in seq:
        delta = offset[k]
        value = direct + delta
        full = int(np.floor(value + 0.5))
        method = "fixed site" if k == "B" else "DIVS lag"
        items.append(
            [
                k,
                delta,
                clock(full).split(".")[0],
                method,
                paired.get(k, ""),
                len(deltas[k]) if k in deltas else "",
                *[relative[s].get(k, "") for s in ("DIVS", "IZH", "IBH")],
            ]
        )
    save(
        "chronology",
        "group offset_s approx_CET method paired_median_s pairs DIVS_rel IZH_rel IBH_rel",
        items,
    )
    save("group_windows", "station group local_lag_s duration_s unit RMS RMS_relative_to_B", levels)
    save(
        "alternate_template",
        "station E_template_offset_s offset_from_B_s group correlation control_max "
        "RMS_over_control",
        checked,
    )
