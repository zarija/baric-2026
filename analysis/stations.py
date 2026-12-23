"""Reconstruct seismic station and bulletin inventories (Section S1)."""

import csv
from collections import defaultdict

from site_geometry import geometry
from study_inputs import ROOT, RSZ_CODES, read_csv, rsz_site, table

EVENTS = {code: event for event, code in RSZ_CODES.items()}
COUNTRY = dict(
    AC="Albania",
    BS="Bulgaria",
    CR="Croatia",
    GE="Hungary",
    HU="Hungary",
    ME="Montenegro",
    RO="Romania",
    SJ="Serbia",
    SL="Slovenia",
)
MEDNET = {"BLY": "Bosnia and Herzegovina", "DIVS": "Serbia", "PDG": "Montenegro"}

# Short place names for map labels. For Ilok, preserve the two distinct sites.
# The channel inventories retain the original instrument descriptions.
LOCALITY = {
    "CR.CR21": "Dežanovac",
    "CR.CR34": "Lipik",
    "CR.MK05": "Daruvar",
    "CR.MK13": "Našice",
    "CR.MK17": "Pakrac",
    "CR.MK18": "Vukovar",
    "CR.MK25": "Ilok (monastery)",
    "CR.MK32": "Ilok (castle)",
    "CR.MK40": "Požega",
    "CR.MK45": "Slavonski Brod",
    "CR.MK47": "Velika",
    "CR.MK50": "Vinkovci",
    "CR.MK58": "Slatina",
    "CR.MK59": "Osijek",
    "CR.MK61": "Županja",
    "CR.MK62": "Drenovci",
    "GE.PSZ": "Piszkéstető",
    "HU.AMBH": "Ambrózfalva",
    "HU.MORH": "Mórágy",
    "MN.BLY": "Banja Luka",
    "MN.DIVS": "Divčibare",
    "MN.PDG": "Podgorica",
    "RO.MDVR": "Moldovița",
    "RO.TIM": "Timișoara",
}

# Reference coordinates for the expanded bulletin inventory in the archive.
# These coordinates do not enter the source fits.
OTHER = {
    # https://www.orfeus-eu.org/stationbook/networks/AC/2002/
    "AC.LSK": ("Leskovik", 40.149899, 20.598700),
    "AC.PHP": ("Peshkopi", 41.684700, 20.440800),
    "AC.PUK": ("Pukë", 42.042599, 19.892599),
    # https://orfeus-eu.org/stationbook/networks/BS/1980/
    "BS.KKB": ("Krupnik", 41.841702, 23.128700),
    "BS.VTS1": ("Vitosha", 42.614399, 23.234301),
    # https://orfeus-eu.org/stationbook/networks/HU/1992/
    "HU.BEHE": ("Becsehely", 46.470600, 16.775700),
    "HU.SOP": ("Sopron", 47.683300, 16.558300),
    "HU.TRPA": ("Tarpa", 48.130400, 22.539100),
    # https://orfeus-eu.org/stationbook/networks/ME/2008/
    "ME.DRME": ("Dračevica", 42.186715, 19.184269),
    # RSZ lists ME.KOME. Use the Z6 listing at Bakovići as a geographical proxy.
    # https://orfeus-eu.org/stationbook/networks/Z6/2022/stations/KOME/2023/
    "ME.KOME": ("Bakovići (Kolašin)", 42.850528, 19.515236),
    # https://potresi.arso.gov.si/doc/dokumenti/porocila_in_publikacije/potresi_v_letu_2023.pdf#page=45
    "SL.CEY": ("Cerknica", 45.7381, 14.4221),
    # https://archive.infp.ro/instrumentatie.php
    "RO.MLR": ("Muntele Roșu (Cheia)", 45.4909, 25.945),
}


def build():
    sites = dict(OTHER)
    for row in read_csv("data/rsz/stations.csv"):
        if row["station"] != "DIVS":
            sites["SJ." + row["station"]] = (
                row["name"].split("-")[0],
                float(row["lat"]),
                float(row["lon"]),
            )
    digital = set()
    for row in table("regional_stations"):
        key = row["site"]
        loc = LOCALITY[key], float(row["lat"]), float(row["lon"])
        d, az = geometry(*loc[1:])
        if (
            sites.setdefault(key, loc) != loc
            or abs(d - float(row["km"])) > 0.006
            or abs(az - float(row["bearing_deg"])) > 0.006
        ):
            raise ValueError(f"Inconsistent regional geometry at {key}")
        digital.add(key)
    charts = {rsz_site(r["station"]) for r in table("chart_primary")}
    # Only the channels matched on the ten control nights enter the initial stack.
    channels = {r["channel"] for r in table("seismic/control_channels")}
    initial = [r for r in table("seismic/public_channels") if r["channel"] in channels]
    if len(initial) != 36 or len(channels) != 36:
        raise ValueError("Initial and control component sets differ")
    additional = [r for r in table("seismic/additional_channels") if r["used"] == "1"]
    first, extra = ({r["station"] for r in group} for group in (initial, additional))
    if (len(first), len(extra), len(charts)) != (14, 9, 7) or first | extra | {
        "MN.DIVS"
    } != digital:
        raise ValueError("Check the station groups against the analysis")
    rates = defaultdict(set)
    for rows, field, column in [
        (initial, "station", "sample_Hz"),
        (additional, "station", "Hz"),
        (table("regional_channels"), "site", "rate_Hz"),
    ]:
        for r in rows:
            rates[r[field]].add(float(r[column]))
    for r in table("seismic/divs_channels"):
        if r["sample_hz"]:
            rates["MN.DIVS"].add(float(r["sample_hz"]))
    recordings = charts | digital
    picks = defaultdict(set)
    for r in read_csv("data/rsz/arrivals.csv"):
        picks[r["Net"] + "." + r["Stat"]].add(EVENTS[r["alert"]])
    remaining = picks.keys() - recordings
    if (len(recordings), len(digital), len(picks), len(remaining)) != (30, 24, 36, 24):
        raise ValueError("Check station counts and bulletin overlap")
    if set(rates) != digital or len({k.split(".")[1] for k in recordings | remaining}) != 54:
        raise ValueError("Check sample rates or ambiguous station codes")

    with (ROOT / "results/stations.csv").open("w", newline="", encoding="utf8") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "station place country kind latitude longitude distance_km bearing_deg "
            "sample_Hz picks".split()
        )
        for key in sorted(recordings | remaining):
            net, code = key.split(".")
            place, lat, lon = sites[key]
            country = MEDNET[code] if net == "MN" else COUNTRY[net]
            kind = (
                "initial"
                if key in first
                else "additional"
                if key in extra
                else "digital+chart"
                if key in digital
                else "chart"
                if key in charts
                else "bulletin"
            )
            km, az = geometry(lat, lon)
            writer.writerow(
                [
                    key,
                    place,
                    country,
                    kind,
                    lat,
                    lon,
                    round(km, 3),
                    round(az, 3),
                    " ".join(f"{r:g}" for r in sorted(rates[key])),
                    " ".join(sorted(picks[key])),
                ]
            )


if __name__ == "__main__":
    build()
