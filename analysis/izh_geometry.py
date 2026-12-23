"""Section S4. Sensitivity of early and late trace speeds to sensor coordinate rounding."""

from contextlib import closing
from pathlib import Path

import numpy as np
from scipy import signal

import arrays
from result_tables import write_table
from study_inputs import read_csv

ROOT = Path(__file__).resolve().parent
SEED, DRAWS, HALF_STEP = 20261212, 10000, 0.00005
PAIR_START, PAIR_END = np.triu_indices(4, 1)


def read(root, name):
    site_key = "site" if name == "array_packets" else "station"
    rows = read_csv(root.parent / "results" / (name + ".csv"))
    return [row for row in rows if row[site_key] == "IZH"]


def write(root, suffix, header, rows):
    write_table("izh_geometry" + suffix, header, rows, digits=5, directory=root.parent / "results")


def delays(data, seconds, center, horizontal):
    """Independent time-domain extraction of the six t_i - t_j in arrays.fit."""
    first = round(center * arrays.HZ) - seconds * arrays.HZ // 2
    x = data[:, first : first + seconds * arrays.HZ]
    x = x - x.mean(axis=1, keepdims=True)
    x /= np.linalg.norm(x, axis=1, keepdims=True)
    zero = x.shape[1] - 1
    results = []
    for i, j, d in zip(PAIR_START, PAIR_END, horizontal):
        width = int(np.ceil(arrays.HZ * (np.linalg.norm(d) / 250 + 0.08)))
        corr = np.correlate(x[i], x[j], "full")
        k = zero - width + np.argmax(corr[zero - width : zero + width + 1])
        a, b, c = corr[k - 1 : k + 2]
        if not (a < b and c < b):
            raise ValueError("Check pair-correlation peak or search boundary")
        fraction = (c - a) / (2 * (2 * b - a - c))
        results.append((k - zero + fraction) / arrays.HZ)
    return np.array(results)


def fit(design, tau):
    """Least squares over all pairs, optionally for many coordinate draws."""
    slow = (np.linalg.pinv(design) @ tau.T).swapaxes(-1, -2)
    speed = 1 / np.linalg.norm(slow[..., :2], axis=-1)
    angle = np.degrees(np.arctan2(slow[..., 0], slow[..., 1])) % 360
    residual = 1000 * arrays.rms(tau - slow @ design.swapaxes(-1, -2))
    return speed, angle, residual, slow


def perturbed(design, latitude):
    """Uniform coordinate quantization scenario. One layout per draw for all packets.

    Keep heights, local map projection and picked delays fixed. The assumed
    horizontal rounding errors have no survey-based probability interpretation.
    """
    rng = np.random.Generator(np.random.PCG64(SEED))
    delta = rng.uniform(-HALF_STEP, HALF_STEP, (DRAWS, 4, 2))
    en = arrays.R * np.radians(delta[..., ::-1]) * [np.cos(np.radians(latitude)), 1.0]
    layouts = np.broadcast_to(design, (DRAWS, *design.shape)).copy()
    layouts[..., :2] += en[:, PAIR_END] - en[:, PAIR_START]
    return layouts


def main(root=ROOT):
    root = Path(root)
    with closing(arrays.read_inputs(root)) as inputs:
        _, wide, llh, fs, off = next(r for r in inputs if r[0] == "IZH")
    xy, bearing, _ = arrays.geometry(llh)
    design = xy[PAIR_END] - xy[PAIR_START]
    data = signal.resample(arrays.band(wide, fs, (0.8, 1, 5, 6)), arrays.SPAN * arrays.HZ, axis=-1)
    targets = [(g, kind, arrays.clock(t), n) for n in (10,) for g, kind, t in arrays.tested("IZH")]
    tau = np.array(
        [delays(data, n, t - off, design) for n in (10,) for g, kind, t in arrays.tested("IZH")]
    )
    two = fit(design, tau)
    primary = {
        (r["hypothesis"], r["window"], r["center_CET"], int(r["seconds"])): r
        for r in read(root, "array_packets")
    }
    reference = [
        [float(primary[tag][f]) for f in ("trace_m_s", "fitted_deg", "residual_ms")]
        for tag in targets
    ]
    np.testing.assert_allclose(np.column_stack(two[:3]), reference, atol=6.0e-7, rtol=0)
    rounded = []
    layouts = perturbed(design, llh[:, 0].mean())
    dim = 2
    speed, azimuth, residual, _ = fit(layouts, tau)
    # Compare packets within each layout. The same microphone coordinates
    # apply to both packets, so separate marginal quantiles lose information.
    index = {(g, kind, n): k for k, (g, kind, _, n) in enumerate(targets)}
    for k, tag in enumerate(targets):
        v = speed[:, k]
        g, _, _, n = tag
        difference = speed[:, index[g, "early", n]] - speed[:, index[g, "late", n]]
        rounded.append(
            [
                *tag,
                dim,
                SEED,
                DRAWS,
                HALF_STEP,
                *np.percentile(v, [5, 50, 95]),
                *np.percentile(azimuth[:, k], [5, 95]),
                *np.percentile(residual[:, k], [5, 95]),
                bearing,
                int(np.sum(abs(azimuth[:, k] - bearing) <= 12)),
                *np.percentile(difference, [5, 50, 95]),
                int(np.sum(difference > 0)),
            ]
        )

    tags = "event packet center_CET seconds "
    write(
        root,
        "_rounding",
        tags + "dimensions seed draws half_step_deg trace_p05_m_s "
        "trace_p50_m_s trace_p95_m_s bearing_p05_deg bearing_p95_deg rms_p05_ms rms_p95_ms "
        "target_deg within_12deg "
        "early_minus_late_p05_m_s early_minus_late_p50_m_s early_minus_late_p95_m_s "
        "early_faster",
        rounded,
    )


if __name__ == "__main__":
    main()
