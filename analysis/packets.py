"""Whole-packet timing on the Barič charts, after delays.main().

This is a retrospective check on selected arrivals. The search around the DIVS
lag cannot independently confirm the arrival. The angular model summarizes
delays. An interpretation as displacement imposes additional assumptions.
"""

from itertools import product

import numpy as np
from scipy.ndimage import median_filter

from delays import NOMINAL, ROWS
from result_tables import write_table
from rsz import STEP
from study_inputs import table

UP = 20
SEARCH = 4
SPEED = 340.0  # illustrative m/s for converting angular amplitude to distance
CHARTS = ("AVAS", "TRUS", "TEKS", "VRSS")
DIGITAL = ("IZH", "IBH", "DIVS")
MEASURES = ("log", "height", "ratio")
FIT_FIELDS = "n sine_s cosine_s constant_s amplitude_s angular_rms_s apparent_m direction_deg"


def write(name, fields, data):
    write_table("packet_" + name, fields, data, digits=7)


def read_charts():
    from rsz import read_profiles

    indexed = read_profiles()
    return {site: indexed[site] for site in CHARTS}


def heights(profile, row):
    """Contiguous red pixels up from the chosen row, including that row."""
    return profile[row].astype(float)


def match(profile, anchor, lag, half):
    """Maximize Pearson r using a grid of interpolated chart columns.

    Interpolation reduces rounding of the lag search. It adds no samples to
    the original chart and cannot restore clipped values or infer precision.
    """
    ref = anchor * UP + np.arange(-half * UP, half * UP + 1)
    shifts = round(lag / STEP * UP) + np.arange(-SEARCH * UP, SEARCH * UP + 1)
    if ref[0] < 0 or ref[-1] + shifts[-1] >= len(profile):
        raise ValueError("Chart comparison crosses the available trace")
    a = profile[ref]
    b = profile[shifts[:, None] + ref]
    a -= a.mean()
    b -= b.mean(axis=1, keepdims=True)
    norm = np.linalg.norm(a) * np.linalg.norm(b, axis=1)
    if not np.all(norm > 0):
        raise ValueError("Flat profile in packet comparison")
    score = (b @ a) / norm
    best = int(score.argmax())
    return (shifts[best] / UP * STEP - lag, score[best], int(best in (0, len(score) - 1)))


def measure(images, pixels):
    """Keep all 30 settings per measure, including excluded prompt overlaps."""
    anchors = {s: int(pixels[s, "C"]["B_column"]) for s in CHARTS}
    lags = {k: float(pixels["VRSS", k]["ground_lag_s"]) for k in "CDE"}
    trials, summary, offsets = [], [], {}
    for site, red in images.items():
        values = {(m, k): [] for m, k in product(MEASURES, "CDE")}
        for row in ROWS:
            h = heights(red, row)
            ratio = h / np.maximum(1, median_filter(h, size=NOMINAL[1]))
            for m, trace in zip(MEASURES, (np.log1p(h), h, ratio)):
                grid = np.arange((len(h) - 1) * UP + 1) / UP
                upsampled = np.interp(grid, np.arange(len(h)), trace)
                for k, shift, half in product("CDE", range(-2, 3), (5, 8)):
                    anchor = anchors[site] + shift
                    val = match(upsampled, anchor, lags[k], half)
                    values[m, k].append(val)
                    trials.append((site, k, m, row, anchor, shift, half, lags[k], *val))
        for (m, k), data in values.items():
            meta = pixels[site, k]
            difference, score, edge = np.transpose(data)
            q10, median, q90 = np.percentile(difference, [10, 50, 90])
            offsets[m, site, k] = median
            summary.append(
                (
                    site,
                    k,
                    m,
                    anchors[site],
                    len(data),
                    q10,
                    median,
                    q90,
                    np.median(score),
                    int(edge.sum()),
                    meta["B_at_image_edge"],
                    meta["event_at_image_edge"],
                    meta["in_prompt_mask"],
                )
            )
    write(
        "trials",
        "station event measure row B_column shift_cols half_width_cols "
        "ground_lag_s difference_s correlation boundary",
        trials,
    )
    write(
        "summary",
        "station event measure B_column n q10_s median_s q90_s median_r "
        "boundary_hits B_at_image_edge event_at_image_edge in_prompt_mask",
        summary,
    )
    return offsets


def fit(names, angles, values, intercept):
    theta = np.radians([angles[s] for s in names])
    y = np.array([values[s] for s in names])
    z = np.column_stack((np.sin(theta), np.cos(theta)))
    if intercept:
        z = np.column_stack((z, np.ones(len(y))))
    coef = np.linalg.lstsq(z, y, rcond=None)[0]
    err = np.mean((y - z @ coef) ** 2) ** 0.5
    amp = np.linalg.norm(coef[:2])
    direction = np.degrees(np.arctan2(-coef[0], -coef[1])) % 360
    return (
        len(y),
        coef[0],
        coef[1],
        coef[2] if intercept else 0.0,
        amp,
        err,
        SPEED * amp,
        direction,
    )


def directions(pixels, offsets):
    # Reuse the digital lags from the 20 s comparisons, including the DIVS
    # envelope only once. The IBH E offset is absent owing to low correlation.
    ref = {r["station"]: r for r in table("delay_offsets")}
    angles = {r["station"]: float(r["bearing_deg"]) for r in table("delay_bearings")}
    raw, fits, omissions = [], [], []
    for measure in MEASURES:
        data = {k: {} for k in ("C", "D", "CD", "E")}
        for s in DIGITAL + CHARTS:
            for k in "CDE":
                if s in DIGITAL:
                    if ref[s][k + "_s"]:
                        data[k][s] = float(ref[s][k + "_s"])
                elif not int(pixels[s, k]["in_prompt_mask"]):
                    data[k][s] = offsets[measure, s, k]
            # Averaging imposes the common C/D pattern as a hypothesis. Use D
            # alone at TRUS because the C maximum overlaps D's prompt motion.
            usable = [data[k][s] for k in "CD" if s in data[k]]
            if usable:
                data["CD"][s] = np.mean(usable)
            raw.append((measure, s, angles[s], *(data[k].get(s, "") for k in data)))
        values = data["CD"]
        for intercept in (0, 1):
            fits.append((measure, "CD", intercept, *fit(list(values), angles, values, intercept)))
            for omit in [(s,) for s in values] + [("AVAS", "TEKS")]:
                kept = [s for s in values if s not in omit]
                omissions.append(
                    (
                        measure,
                        "CD",
                        "+".join(omit),
                        intercept,
                        *fit(kept, angles, values, intercept),
                    )
                )
    write("offsets", "measure station bearing_deg C_s D_s CD_mean_s E_s", raw)
    write("fits", "measure event free_intercept " + FIT_FIELDS, fits)
    write("omissions", "measure event omitted free_intercept " + FIT_FIELDS, omissions)


def main():
    pixels = {
        (r["station"], r["event"]): r for r in table("delay_pixels") if r["station"] in CHARTS
    }
    if set(pixels) != set(product(CHARTS, "CDE")):
        raise ValueError("Missing B anchors or prompt flags for the four packet charts")
    directions(pixels, measure(read_charts(), pixels))


if __name__ == "__main__":
    main()
