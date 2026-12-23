"""Decode the GFS forecast used in the airwave checks in Sections S1 and S4.
Supports the archived GRIB2 templates 3.0, 4.0 and 5.0 only.
Below-terrain values can be model extrapolations.
"""

import csv
import math
from datetime import datetime, timedelta
from hashlib import sha256
from math import isfinite
from pathlib import Path
from struct import unpack_from

HERE = Path(__file__).resolve().parent
RUN = HERE.parent / "data/atmosphere"
DIGESTS = {
    "gfs.grib2": "57e6f06154b8e00c2b1c1c27597bb01dc7594d59179ef5937ef9096d05d6725a",
}
FIELDS = {
    (3, 5): "height_gpm",
    (0, 0): "temperature_K",
    (2, 2): "east_wind_m_s",
    (2, 3): "north_wind_m_s",
}


def require(test, detail):
    if not test:
        raise ValueError(detail)


def source(name):
    raw = (RUN / name).read_bytes()
    require(sha256(raw).hexdigest() == DIGESTS[name], name)
    return raw


def messages(raw):
    pos = 0
    while pos < len(raw):
        require(
            raw[pos : pos + 4] == b"GRIB" and raw[pos + 6 : pos + 8] == b"\x00\x02",
            "GRIB2 discipline",
        )
        end = pos + unpack_from(">Q", raw, pos + 8)[0]
        require(end <= len(raw) and raw[end - 4 : end] == b"7777", "GRIB2 footer")
        pos += 16
        sections = {}
        for tag in (1, 3, 4, 5, 6, 7):
            size, code = unpack_from(">IB", raw, pos)
            require(code == tag and 5 <= size <= end - 4 - pos, "section sequence")
            sections[tag] = raw[pos : pos + size]
            pos += size
        require(pos == end - 4, "message length")
        pos = end
        yield sections


def decode(s, n):
    # WMO GRIB2, data representation template 5.0. All scales in this
    # fixed subset are nonnegative, and each isobaric field has no bitmap.
    count, template, ref, exp, dec, width, kind = unpack_from(">IHfHHBB", s[5], 5)
    body = s[7][5:]
    require(count == n and template == kind == 0 and s[6][5:] == b"\xff", "simple packing")
    require(
        exp < 20 and dec < 10 and 0 < width < 24 and len(body) == (n * width + 7) // 8, "scales"
    )
    bits = int.from_bytes(body, "big")
    mask = (1 << width) - 1
    values = [
        (ref + (((bits >> (len(body) * 8 - width * i)) & mask) << exp)) / 10**dec
        for i in range(1, n + 1)
    ]
    require(all(map(isfinite, values)), "missing values")
    return values


def gfs():
    levels = {}
    for number, s in enumerate(messages(source("gfs.grib2")), 1):
        cycle = datetime(*unpack_from(">H5B", s[1], 12))
        require(cycle == datetime(2026, 12, 12), "GFS cycle")
        grid, product = s[3], s[4]
        nx, ny, angle = unpack_from(">III", grid, 30)
        require((nx, ny, angle, grid[71]) == (69, 41, 0, 64), "grid size or scanning order")
        require(unpack_from(">I", grid, 6)[0] == nx * ny and grid[12:14] == bytes(2), "grid type")
        coords = (*unpack_from(">II", grid, 46), *unpack_from(">IIII", grid, 55))
        require(tuple(v / 1e6 for v in coords) == (41, 13, 51, 30, 0.25, 0.25), "grid bounds")
        if product[22] != 100:
            continue
        require(product[7:9] == bytes(2) and product[23] == 0, "isobaric template")
        require(unpack_from(">BI", product, 17) == (1, 3), "forecast lead time")
        hpa = unpack_from(">I", product, 24)[0] / 100
        field = FIELDS[tuple(product[9:11])]
        row = levels.setdefault(hpa, {})
        require(field not in row, "duplicate pressure field")
        row[field] = decode(s, nx * ny)
    require(
        number == 236 and len(levels) == 41 and min(levels) == 0.01 and max(levels) == 1000,
        "incomplete subset",
    )
    # Nearest grid point to the assumed reference, 44.75 N and 20.25 E.
    k = 15 * nx + 29
    rows, last = [], None
    for hpa, fields in sorted(levels.items(), reverse=True):
        require(set(fields) == set(FIELDS.values()), "missing field")
        z = fields["height_gpm"]
        require(last is None or all(a < b for a, b in zip(last, z)), "vertical ordering")
        last = z
        row = dict(
            valid_utc=(cycle + timedelta(hours=3)).isoformat() + "Z",
            pressure_hPa=hpa,
            grid_lat_deg=44.75,
            grid_lon_deg=20.25,
        )
        for key in FIELDS.values():
            vals = fields[key]
            row[key] = round(vals[k], 5)
        rows.append(row)
    return rows


if __name__ == "__main__":
    from delays import receiver_geometry

    _, bearings = receiver_geometry()
    rows = gfs()
    for site in ("AVAS", "IZH"):
        theta = math.radians(bearings[site])
        for row in rows:
            row[site + "_azimuth_deg"] = round(bearings[site], 5)
            row[site + "_effective_m_s"] = round(
                20.05 * math.sqrt(row["temperature_K"])
                + row["east_wind_m_s"] * math.sin(theta)
                + row["north_wind_m_s"] * math.cos(theta),
                3,
            )
    with (HERE.parent / "results/atmosphere.csv").open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
