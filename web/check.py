"""Check the public pages independently of the scientific build.

The viewer must hold 30 minutes of each channel. The explainer tables must match
results/events.csv, and every page may load only files from this folder. Each
page's link preview must point to its own address and picture.
"""

import base64
import csv
import json
import re
from html.parser import HTMLParser
from pathlib import Path

WEB = Path(__file__).resolve().parent
SITE = "https://zarija.github.io/baric-2026/"
PAGES = ("index.html", "sr.html", "viewer.html")
EXPLAINERS = ("index.html", "sr.html")
PREVIEWS = {"index.html": "preview-en.png", "sr.html": "preview-sr.png",
            "viewer.html": "preview-viewer.png"}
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


class Page(HTMLParser):
    """Collect the links, preview tags and table cells of one page."""

    def __init__(self, path):
        super().__init__()
        self.links, self.ids, self.rows, self.cell = [], set(), [], None
        self.preview = {"og:url": [], "og:image": []}
        self.feed(path.read_text(encoding="utf8"))

    def handle_starttag(self, tag, attrs):
        self.links += [(tag, value) for key, value in attrs if key in ("href", "src")]
        self.ids.update(value for key, value in attrs if key == "id")
        if tag == "meta":
            meta = dict(attrs)
            key = meta.get("property")
            if key in self.preview:
                self.preview[key].append(meta.get("content"))
        elif tag == "tr":
            self.rows.append([])
        elif tag in ("th", "td"):
            self.cell = []

    def handle_endtag(self, tag):
        if tag in ("th", "td") and self.cell is not None:
            self.rows[-1].append("".join(self.cell).strip())
            self.cell = None

    def handle_data(self, data):
        if self.cell is not None:
            self.cell.append(data)


def check_pages():
    with (WEB.parent / "results/events.csv").open(encoding="utf8") as f:
        events = {row["event"]: row for row in csv.DictReader(f)}
    for name in PAGES:
        page = Page(WEB / name)
        address = SITE if name == "index.html" else SITE + name
        if page.preview["og:url"] != [address]:
            raise ValueError(f"{name} must have one og:url pointing to {address}")
        # Pages publishes img/ unchanged, so the local file is the deployed preview.
        image = f"{SITE}img/{PREVIEWS[name]}"
        if page.preview["og:image"] != [image] or not (WEB / "img" / PREVIEWS[name]).is_file():
            raise ValueError(f"{name} must have one og:image pointing to {image}")
        for tag, url in page.links:
            if re.match(r"[a-z]+:", url):
                if tag != "a":
                    raise ValueError(f"{name} loads {url} from another site")
            elif url.startswith("#"):
                if url[1:] not in page.ids:
                    raise ValueError(f"{name} links to missing section {url}")
            elif not (WEB / url.split("#")[0]).is_file():
                raise ValueError(f"{name} links to missing file {url}")
        if name not in EXPLAINERS:
            continue
        # Table 1: event, time, part of the site, percent of B and tons of TNT.
        rows = [row for row in page.rows if row and row[0].split()[0] in events]
        if [row[0].split()[0] for row in rows] != list(events):
            raise ValueError(f"{name} lists different events from results/events.csv")
        for row in rows:
            expected = events[row[0].split()[0]]
            numbers = [re.sub(r"\D", "", cell) for cell in row[3:5]]
            if [row[1]] + numbers != [expected[k] for k in ("origin_CET", "percent_B", "TNT_t")]:
                raise ValueError(f"{name} differs from results/events.csv for {row[0]}")


if __name__ == "__main__":
    validate(payload(WEB / "figure2.js"))
    check_pages()
    print("Verified 30 minutes of Divčibare and Gura Zlata viewer data.")
    print(f"Checked links and previews on {len(PAGES)} pages. Tables match results/events.csv.")
