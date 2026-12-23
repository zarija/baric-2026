"""Inspect the public viewer channels independently of the scientific build."""

import base64
import json
from pathlib import Path

WEB = Path(__file__).resolve().parent
DIVS = {"BHZ", "BHN", "BHE"}
IZH = {"IZH1", "IZH2", "IZH3", "IZH4"}
BANDS = ("", "Low", "High")
BEAMS = {kind + band for kind in ("early", "late") for band in BANDS}
RMS = {"divsRms", "highRms"} | {"izhRms" + band for band in BANDS}


def payload(path):
    """Read the data object without evaluating the surrounding JavaScript."""
    text = path.read_text(encoding="utf8")
    marker = "window.BARIC="
    if text.count(marker) != 1:
        raise ValueError(f"Expected a single viewer export in {path}")
    return json.JSONDecoder().raw_decode(text, text.index(marker) + len(marker))[0]


def validate(public):
    if (public["start"], public["duration"]) != (12_900, 1_800):
        raise ValueError("Expected 03:35 to 04:05 CET")
    shown = public["samples"]
    if set(shown) != DIVS | IZH | BEAMS | RMS | {"divs", "high"}:
        raise ValueError("Unexpected viewer channels")
    for name, trace in shown.items():
        hz = 1 if name in RMS else 20 if name in IZH | BEAMS else 40
        if trace["hz"] != hz or trace.get("raw", False) != (name in DIVS | IZH):
            raise ValueError(f"Unexpected rate or sample format for {name}")
        data = base64.b64decode(trace["data"], validate=True)
        if len(data) != 4 * hz * public["duration"]:
            raise ValueError(f"Expected 30 minutes of samples for {name}")
        # RMS times are bin centers. DIVS starts slightly after the whole second.
        start = public["start"] + (0.5 if name in RMS else 0)
        if name in IZH | BEAMS or name.startswith("izhRms"):
            if trace["start"] != start:
                raise ValueError(f"Unexpected Gura Zlata clock for {name}")
        elif not start <= trace["start"] < start + 1 / 40:
            raise ValueError(f"Unexpected Divčibare clock for {name}")


if __name__ == "__main__":
    validate(payload(WEB / "figure2.js"))
    print("Verified 30 minutes of Divčibare and Gura Zlata viewer data.")
