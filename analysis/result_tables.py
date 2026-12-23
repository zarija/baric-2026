"""Write positional CSV rows in a fixed order and check their width."""

import csv

import numpy as np

from study_inputs import RESULTS


def write_table(name, fields, rows, *, digits=None, directory=RESULTS):
    """Use the precision specified for this table, leaving integers and labels intact.

    Names are relative to the results directory, without the .csv suffix.
    A few array analyses also support a caller-supplied output directory.
    """
    path = directory / (name + ".csv")
    path.parent.mkdir(parents=True, exist_ok=True)
    columns = fields.split()
    with path.open("w", encoding="utf8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(columns)
        for number, row in enumerate(rows, start=2):
            if len(row) != len(columns):
                raise ValueError(
                    f"{path.name} row {number}: expected {len(columns)} fields, got {len(row)}"
                )
            if digits is not None:
                row = [
                    round(float(x), digits) if isinstance(x, (float, np.floating)) else x
                    for x in row
                ]
            writer.writerow(row)
