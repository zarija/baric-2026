"""Compare the C/D airwave delays with the seismic locations (Section S3).

The angular fit without AVAS and TEKS is already reported by packets.py in
packet_omissions.csv. Here we contrast their peak columns and test the
independent predictions from the seismic positions at all seven receivers.
"""

import numpy as np

from result_tables import write_table
from rsz import STEP
from study_inputs import table


def unit(deg):
    """East and north components of the receiver direction."""
    angle = np.deg2rad(deg)
    return np.array([np.sin(angle), np.cos(angle)])


def positions(selection):
    """East and north offsets in meters relative to B."""
    return {
        row["event"]: np.array([float(row["east_m"]), float(row["north_m"])])
        for row in table("regional_fits")
        if row["selection"] == selection and row["variant"] == "base" and row["event"] in ("C", "D")
    }


def chart_check():
    """Compare the unfiltered peak intervals, in chart columns, at opposite bearings."""
    peaks = {
        (r["station"], r["event"]): int(r["event_column"]) - int(r["B_column"])
        for r in table("delay_pixels")
    }
    avala = [peaks["AVAS", event] for event in "CD"]
    tekeris = [peaks["TEKS", event] for event in "CD"]
    contrast = (np.mean(avala) - np.mean(tekeris)) * STEP
    write_table(
        "regional_chart_check",
        "avas_BC_cols avas_BD_cols teks_BC_cols teks_BD_cols contrast_s",
        [[*avala, *tekeris, round(contrast, 7)]],
    )


def airwave_predictions():
    """Fit one common time offset, weighting each receiver equally.

    Recorded values are excess lags relative to DIVS. At TRUS only D can
    be used, so both the observation and the projection use D alone.
    """
    rows = [r for r in table("packet_offsets") if r["measure"] == "log"]
    measured = np.array([float(row["CD_mean_s"]) for row in rows])
    for selection in ("nominal", "all40"):
        xy = positions(selection)
        for speed, array_speed in ((330, 330), (340, 340), (350, 350), (340, 380)):
            predicted = []
            for row in rows:
                events = "D" if row["station"] == "TRUS" else "CD"
                location = np.mean([xy[event] for event in events], axis=0)
                effective = array_speed if row["station"] in ("IBH", "IZH") else speed
                predicted.append(-location @ unit(float(row["bearing_deg"])) / effective)
            difference = measured - predicted
            offset = np.mean(difference)
            rms = np.std(difference)
            correlation = np.corrcoef(measured, predicted)[0, 1]
            for row, observed, projection, residual in zip(
                rows, measured, predicted, difference - offset
            ):
                values = (observed, projection, offset, residual, rms, correlation)
                yield [
                    selection,
                    speed,
                    array_speed,
                    row["station"],
                    row["bearing_deg"],
                    *[round(value, 7) for value in values],
                ]


def compare():
    chart_check()
    write_table(
        "airwave_check",
        "selection speed_m_s array_speed_m_s site bearing_deg recorded_s projection_s "
        "common_s residual_s rms_s correlation",
        airwave_predictions(),
    )
