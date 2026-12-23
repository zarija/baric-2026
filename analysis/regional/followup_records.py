"""Read regional request logs, station metadata, bulletin picks and native MiniSEED counts."""

import csv
import datetime as dt
import re
from hashlib import sha256
from xml.etree import ElementTree as ET

import numpy as np

import mseed_local
from study_inputs import REGIONAL_END, REGIONAL_START, T0_UTC, first_arrivals, sec

EVENT = dt.date(2026, 12, 12)
DIVS = "MN.DIVS..BHZ"
DIVS_SHA = "32299f148e869e7f79656f1bc7b8edc3abe7cbaa242ea7d0f7550a14b1c8df30"


def saved_requests(folder):
    with (folder / "requests.csv").open(encoding="utf8", newline="") as src:
        for row in csv.DictReader(src):
            if row["status"] == "saved":
                yield row


def saved_digests(folder):
    return {row["file"]: row["sha256"] for row in saved_requests(folder)}


def verified_bytes(folder, row):
    data = (folder / row["file"]).read_bytes()
    if len(data) != int(row["bytes"]) or sha256(data).hexdigest() != row["sha256"]:
        raise ValueError(row["file"])
    return data


def station_xml(raw, error="Unexpected XML declaration"):
    if b"<!DOCTYPE" in raw or b"<!ENTITY" in raw:
        raise ValueError(error)
    return ET.fromstring(raw)


def stations(doc):
    for net in doc.findall("{*}Network"):
        for station in net.findall("{*}Station"):
            yield net.get("code") + "." + station.get("code"), station


def covers_event(ch):
    return (
        ch.get("startDate", "")[:19] <= REGIONAL_START
        and ch.get("endDate", "9999")[:19] >= REGIONAL_END
    )


def picks():
    """B's first arrival at each regional station, in seconds from 02:10 UTC."""
    values = {}
    for site, row in first_arrivals()["B"].items():
        if re.fullmatch(r"[A-Z0-9]{1,2}\.[A-Z0-9]{1,5}", site):
            values[site] = sec(row["Time_UTC"]) - T0_UTC
    return values


def records(path, date):
    """Return contiguous segments in native counts, relative to 02:10 UTC."""
    segments, quality = mseed_local.read_with_quality(path)
    # A midnight request may include a leading block from the preceding day.
    bad = {q["id"] for q in quality if q["data_quality_or"]}
    return [
        (sid, start + (dt.date.fromisoformat(q["day0"]) - date).days * 86400 - T0_UTC, hz, x)
        for (sid, start, hz, x), q in zip(segments, quality)
        if sid not in bad
    ]


def complete(segments, channels, left, right, divs_timing=False):
    """Require a single continuous record. Allow one endpoint sample of rounding."""
    traces = {}
    seen = set()
    for sid, start, hz, x in segments:
        if sid not in channels or not 20 <= hz <= 250 or not np.isfinite(start):
            continue
        stop = start + len(x) / hz
        if start >= right or stop <= left:
            continue
        if sid in seen:  # A gap, overlap or rate change makes this channel ineligible.
            traces.pop(sid, None)
            continue
        seen.add(sid)
        override = divs_timing and sid == DIVS and channels[sid] == 20 and hz == 40
        if (not override and channels[sid] != hz) or start > left + 1 / hz or stop < right - 1 / hz:
            continue
        if np.ma.is_masked(x) or not np.isfinite(x).all() or np.ptp(x.astype(float)) == 0:
            continue
        traces[sid] = (start, hz, x)
    return traces
