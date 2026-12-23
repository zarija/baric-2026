"""Shared paths and CSV conventions for the yield calculations in Sections S4–S5."""

import csv

from study_inputs import RESULTS


def save(name, rows):
    out = RESULTS / "yields"
    out.mkdir(parents=True, exist_ok=True)
    with (out / f"{name}.csv").open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {k: round(float(v), 9) if isinstance(v, float) else v for k, v in row.items()}
            )
