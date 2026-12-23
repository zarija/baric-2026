"""Read the seven chart profiles and check them against any local daily charts."""

import numpy as np
from PIL import Image

from result_tables import write_table as table
from study_inputs import ROOT, T0, clock, sec

SOURCE = ROOT / "data/rsz"

LABELS = dict(
    AVAS=("Avala", "EHZ"),
    TRUS=("Trudelj", "SHZ"),
    TEKS=("Tekeris", "EHZ"),
    DIVS=("Divcibare", "BHZ"),
    FRGS=("FruskaGora", "BHZ"),
    GRUS=("Gruza", "BHZ"),
    VRSS=("Vrsacki breg", "SHZ"),
)
LEFT, END = 71, 1016
STEP = 1800 / (END - LEFT)
START = sec("03:30:00")  # CET. The chart row reads 02:30 and agrees with UTC.
CUT = 3.0


def time(x):
    return START + (x - LEFT + 0.5) * STEP


def read_profiles():
    # Each series is the upward run of red pixels from one baseline, inclusive.
    data = np.genfromtxt(SOURCE / "daily_heights.csv", delimiter=",", names=True, dtype=int)
    assert np.array_equal(data["column"], np.arange(1024))
    profiles = {code: {} for code in LABELS}
    for key in data.dtype.names[1:]:
        station, row = key.split("_")
        profiles[station][int(row)] = data[key]
    for code in LABELS:
        assert np.array_equal(np.flatnonzero(profiles[code][159]), np.arange(LEFT, END))
        path = SOURCE / (code + ".2.gif")
        if not path.exists():
            continue
        with Image.open(path) as im:
            assert im.n_frames == 1 and im.size == (1024, 780) and im.mode == "P"
            assert im.getpalette()[117:120] == [252, 0, 64]
            red = np.asarray(im) == 39
        for row, expected in profiles[code].items():
            # A sentinel ends a run that reaches the top of the image.
            h = np.argmax(np.vstack((~red[row::-1], np.ones(1024, bool))), axis=0)
            if not np.array_equal(h, expected):
                raise ValueError(f"Daily chart mismatch at {code}, row {row}")
    return profiles


def peak(r, x, pad=1):
    return x - pad + np.argmax(r[x - pad : x + pad + 1])


def digital_check(h, picks, ground, off):
    # Compare the entire row with vertical ground motion binned to chart columns.
    edges = np.ceil(40 * (START - T0 - off + STEP * np.arange(END - LEFT + 1))).astype(int)
    assert edges[0] >= 0 and edges[-1] <= len(ground)
    rms = np.array([np.mean(ground[i:j] ** 2) ** 0.5 for i, j in zip(edges, edges[1:])])
    table(
        "divs_bins",
        "column center_CET connected_red_px rms_1_9Hz_counts",
        ((x, clock(time(x)), h[x], round(rms[x - LEFT], 5)) for x in range(LEFT, END)),
    )
    # Fixed support for every shift. Positive lag samples the digital signal later.
    xs = np.arange(LEFT + 30, END - 30)
    lags = np.arange(-30, 31)
    cc = [np.corrcoef(np.log1p(h[xs]), np.log(rms[xs - LEFT + k]))[0, 1] for k in lags]
    table(
        "divs_clock",
        "offset_columns delay_s r_log_height_log_RMS",
        ((k, round(k * STEP, 3), round(r, 6)) for k, r in zip(lags, cc)),
    )
    ix = [int((p - START) // STEP) + LEFT for p in picks]
    print("DIVS RSZ picks in columns", ix, "best lag", lags[np.argmax(cc)], "r", round(max(cc), 5))
    assert ix == [411, 751] and lags[np.argmax(cc)] == 0
    assert all(h[x] > 4 * h[x - 1] and rms[x - LEFT] > 4 * rms[x - LEFT - 1] for x in ix)
