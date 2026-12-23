"""Inspect the public viewer channels independently of the scientific build."""

import base64
import json
from pathlib import Path

WEB = Path(__file__).resolve().parent
GROUND = {"BHZ", "BHN", "BHE", "divs", "high", "divsRms", "highRms"}


def payload(path):
    """Read the data object without evaluating the surrounding JavaScript."""
    text = path.read_text(encoding="utf8")
    marker = "window.BARIC="
    if text.count(marker) != 1:
        raise ValueError(f"Expected a single viewer export in {path}")
    return json.JSONDecoder().raw_decode(text, text.index(marker) + len(marker))[0]


def check():
    public = payload(WEB / "figure2.js")
    shown = public.pop("samples")
    if set(shown) != GROUND | {"izhRms"}:
        raise ValueError("Unexpected public viewer channels")
    pressure = shown["izhRms"]
    rms = base64.b64decode(pressure["data"], validate=True)
    if pressure["hz"] != 1 or pressure.get("raw") or len(rms) != 4 * public["duration"]:
        raise ValueError("The public viewer may include only aggregated pressure")
    if (public["start"], public["duration"]) != (12_900, 1_800):
        raise ValueError("Expected 03:35 to 04:05 CET")
    print("Verified the public viewer channels.")


if __name__ == "__main__":
    check()
