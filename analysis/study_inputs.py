"""Shared inputs for the event table, scientific figures and waveform viewer.

Clock times count seconds from midnight in the stated time zone. The study
starts at 03:10 CET (T0), the same instant as 02:10 UTC (T0_UTC). Subtract
the matching start from a clock time to get seconds into the recording.
Event lags are time differences relative to B and need no zone conversion.
Keep measurement precision until display.
"""

import csv
from decimal import Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT / "figures"
RESULTS = ROOT / "results"
EVENTS = ("A", "B", "B′", "C", "D", "E")
RSZ_CODES = dict(A="sss2026ygnt", B="sss2026ygnw", D="sss2026ygoa", E="sss2026ygof")
REGIONAL_START = "2026-12-12T02:32:00"  # UTC
REGIONAL_END = "2026-12-12T03:13:00"
REFERENCE_SPEED = 5.79  # km/s, adopted regional P-wave speed


def sec(value):
    """Seconds from midnight in the supplied clock's time zone."""
    hours, minutes, seconds = value.split(":")
    return 3600 * int(hours) + 60 * int(minutes) + float(seconds)


T0 = int(sec("03:10:00"))
T0_UTC = int(sec("02:10:00"))
CET_OFFSET = T0 - T0_UTC
START = sec("03:35:00")  # Start of the displayed half hour, CET


def control_window(start, stop):
    """Convert whole-second CET clock times to offsets from the recording start."""
    return int(sec(start)) - T0, int(sec(stop)) - T0


EARLY_CONTROL = control_window("03:11:00", "03:35:00")
SEISMIC_CONTROLS = (EARLY_CONTROL, control_window("03:57:00", "04:09:00"))
PRESSURE_CONTROLS = (EARLY_CONTROL, control_window("04:35:00", "04:59:00"))

# The full-record scan does not use these centers. They label detected
# peaks and center targeted ±4 s searches, including the direct C–D check.
SEARCH_CENTERS = dict(A=-191.0, B=0.0, C=103.0, D=226.0, E=648.0)
CD_SEARCH_CENTER = 122.6  # seconds after C

# These lag targets (s relative to B) are fixed before the later tests.
# They are deliberately separate from event_lags(), which reads the measurements
# after the run. verify.py compares these inputs with the regenerated tables.
B_AFTER_T0 = 30 * 60 + 37.7  # B origin at 03:40:37.7 CET
DIVS_LAGS = dict(A=-191.15, B=0.0, C=102.875, D=225.475, E=647.5)
REGIONAL_REPEAT = 53.975  # at the 14 initial stations, tested on the other nine

# For celerity use the all-station bulletin medians for A and E, the nearby
# subset for D, and DIVS for C (no bulletin). The historical IPH search
# window for D instead used its DIVS lag. These are not new origin estimates.
CELERITY_LAGS = dict(A=-190.7, B=0, C=DIVS_LAGS["C"], D=225.8, E=647.7)
IPH_WINDOW_LAGS = {**CELERITY_LAGS, "D": DIVS_LAGS["D"]}


def read_csv(path):
    """Read an absolute path or a path relative to the release root."""
    with (ROOT / path).open(newline="", encoding="utf8") as f:
        return list(csv.DictReader(f))


def table(name):
    """Read a result table by name, e.g. table("seismic/public_targets")."""
    return read_csv(RESULTS / (name + ".csv"))


def clock(s):
    """Display seconds since midnight to tenths for bookkeeping."""
    hh, tail = divmod(round(s * 10), 36000)
    mm, ds = divmod(tail, 600)
    return f"{hh:02d}:{mm:02d}:{ds / 10:04.1f}"


def rsz_site(code):
    """Return the bulletin network and station for a code in the RSZ station list."""
    return ("MN." if code == "DIVS" else "SJ.") + code


def first_arrivals(rows=None):
    """Keep the earliest RSZ pick per event and network.station, in original UTC."""
    events = {code: event for event, code in RSZ_CODES.items()}
    first = {event: {} for event in RSZ_CODES}
    if rows is None:
        rows = read_csv("data/rsz/arrivals.csv")
    for row in rows:
        by_site = first[events[row["alert"]]]
        site = row["Net"] + "." + row["Stat"]
        if site not in by_site or sec(row["Time_UTC"]) < sec(by_site[site]["Time_UTC"]):
            by_site[site] = row
    return first


def pick_times(first):
    """Convert the first arrivals to local seconds after midnight for chart comparisons."""
    return {
        event: {site: sec(row["Time_UTC"]) + CET_OFFSET for site, row in by_site.items()}
        for event, by_site in first.items()
    }


def event_lags():
    """Combine Divčibare A–E lags with the regional B′ measurement.

    The two original station groups peaked at the same lag in the ±1 s
    search around +54 s. The nine additional stations test this fixed lag.
    Preserve decimal precision until the final clock or interval is rounded.
    """
    lags = {r["group"]: Decimal(r["offset_s"]) for r in table("chronology")}
    groups = {"regional_HHZ", "CR_MK"}
    peaks = {
        r["set"]: Decimal(r["best_within_1s"])
        for r in table("seismic/public_targets")
        if r["set"] in groups
        and r["candidate"] == "probe54"
        and (r["low_Hz"], r["high_Hz"], r["template_s"]) == ("5", "13", "16")
    }
    if peaks.keys() != groups or len(set(peaks.values())) != 1:
        raise ValueError("Check the B′ lag at the two initial groups of stations")
    lags["B′"] = peaks["regional_HHZ"]
    return lags


def divs_pick():
    """Return the RSZ pick for B at Divčibare in seconds after midnight CET."""
    (utc,) = {r["B_UTC"] for r in table("station_pairs") if r["station"] == "MN.DIVS"}
    return sec(utc) + CET_OFFSET


def main_origin():
    """Origin of B at the reference speed, in seconds after midnight CET."""
    (value,) = (
        Decimal(row["seconds_after_midnight_CET"])
        for row in table("origins")
        if row["group"] == "B" and float(row["speed_km_s"]) == REFERENCE_SPEED
    )
    return value


def event_times():
    """Return origin times and elapsed seconds for Table 1 and Figure 3f.

    Subtract unrounded lags before rounding elapsed time. Subtracting two
    printed clock times can give a different final second.
    """
    origin = main_origin()
    lags = event_lags()
    clock = {event: origin + lags[event] for event in EVENTS}
    elapsed = {event: round(lags[event] - lags["A"]) for event in EVENTS}
    return clock, elapsed
