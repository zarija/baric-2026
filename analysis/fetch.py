"""Retrieve missing waveform and response files directly from their archives."""

import argparse
import hashlib
import http.client
import itertools
import os
import re
import struct
import time
from datetime import datetime, timedelta
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen

from verify import ROOT, inputs, read

RECLEN = 512  # Bytes per MiniSEED record in the study files.


def original_bytes(row, data):
    """Require the original SHA-256, including after restoring an XML export time."""
    if hashlib.sha256(data).hexdigest() == row["sha256"]:
        return data
    if row["path"].endswith(".xml") and row["xml_created_utc"]:
        # SeisComP stamps each response with its generation time. Never change
        # station or channel epochs, response values or waveform timestamps.
        tag = b"<Created>" + row["xml_created_utc"].encode("ascii") + b"</Created>"
        restored = re.sub(rb"<Created>[^<]+</Created>", tag, data, count=1)
        if hashlib.sha256(restored).hexdigest() == row["sha256"]:
            return restored
    raise ValueError("archive response differs from the study copy")


def request(url, limit):
    with urlopen(url, timeout=90) as response:
        if response.status != 200:
            raise ValueError(f"HTTP {response.status}")
        return response.read(limit)


def wider_request(row):
    """Recover the study file when an archive changes which edge records it returns.

    Request 30 s more at each end. For each channel, try keeping or dropping the
    record at either limit of the original window. Records are never altered and
    the result must still match the original SHA-256.
    """
    limits, url = [], row["source"]
    for key, seconds in (("starttime", -30), ("endtime", 30)):
        stamp = re.search(rf"[?&]{key}=([^&]+)", url)[1]
        limits.append(datetime.fromisoformat(stamp))
        wide = (limits[-1] + timedelta(seconds=seconds)).isoformat()
        url = url.replace(f"{key}={stamp}", f"{key}={wide}")
    data = request(url, 2 * int(row["bytes"]) + 2**20)
    if not data or len(data) % RECLEN:
        raise ValueError("expected complete 512-byte MiniSEED records")
    channels = {}
    for i in range(0, len(data), RECLEN):
        record = data[i : i + RECLEN]
        if not record[:6].isdigit() or record[6] not in b"DRQM":
            raise ValueError("invalid MiniSEED record header")
        # Bytes 8-17 identify the channel and 20-29 give the start time in UTC.
        year, day, h, m, s, fraction = struct.unpack_from(">2H3BxH", record, 20)
        start = datetime(year, 1, 1, h, m, s, 100 * fraction) + timedelta(days=day - 1)
        if start.year != year:
            raise ValueError("invalid MiniSEED day of year")
        channels.setdefault(record[8:18], []).append((start, record))
        # The largest study request has nine channels, with four edge choices each.
        if len(channels) > 9:
            raise ValueError("unexpected number of MiniSEED channels")
    choices = []
    for records in channels.values():
        first = max(sum(start <= limits[0] for start, _ in records) - 1, 0)
        stop = sum(start <= limits[1] for start, _ in records)
        choices.append(
            [
                b"".join(record for _, record in records[a:b])
                for a in (first, first + 1)
                for b in (stop, stop - 1)
            ]
        )
    for parts in itertools.product(*choices):
        if sum(map(len, parts)) == int(row["bytes"]):
            whole = b"".join(parts)
            if hashlib.sha256(whole).hexdigest() == row["sha256"]:
                return whole
    raise ValueError("archive response differs from the study copy")


def retrieve(row, path):
    data = request(row["source"], int(row["bytes"]) + 1024)
    try:
        data = original_bytes(row, data)
    except ValueError:
        if path.suffix != ".mseed":
            raise
        data = wider_request(row)
    if len(data) != int(row["bytes"]):
        raise ValueError("file size differs from the manifest")
    path.parent.mkdir(parents=True, exist_ok=True)
    # Close the verified download before renaming it on the same filesystem.
    # This also works on FAT32 and exFAT, which do not support hard links.
    out = NamedTemporaryFile(dir=path.parent, delete=False)
    temporary = Path(out.name)
    try:
        with out:
            out.write(data)
            out.flush()
            os.fsync(out.fileno())
        if os.path.lexists(path):
            raise FileExistsError(f"{path.name} appeared during download. Left it unchanged.")
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--list", action="store_true", help="check local files and list missing requests offline"
    )
    args = parser.parse_args()
    missing = []
    problems = []
    for row in read(ROOT / "inputs.csv"):
        if row["delivery"] != "provider":
            continue
        path = ROOT / row["path"]
        if not path.resolve().is_relative_to(ROOT / "data") or path.suffix not in (
            ".xml",
            ".mseed",
        ):
            raise SystemExit(f"Unexpected provider path: {row['path']}")
        if not path.exists() and not path.is_symlink():
            missing.append((row, path))
        elif not path.is_file():
            problems.append(f"{row['path']}: expected a regular file")
        elif path.stat().st_size != int(row["bytes"]):
            problems.append(f"{row['path']}: wrong size (expected {row['bytes']} bytes)")
        elif hashlib.sha256(path.read_bytes()).hexdigest() != row["sha256"]:
            problems.append(f"{row['path']}: SHA-256 mismatch")
    if problems:
        print("Existing files left unchanged:", *problems, sep="\n  ", flush=True)
        raise SystemExit("Move these files aside and run make fetch again.")
    size = sum(int(row["bytes"]) for row, _ in missing)
    print(f"{len(missing)} missing provider files ({size / 1e6:.1f} MB).")
    if args.list:
        for row, path in missing:
            print(path.name, row["source"])
        return
    failures = 0
    for i, (row, path) in enumerate(missing, 1):
        print(f"[{i}/{len(missing)}] {path.name}", flush=True)
        try:
            retrieve(row, path)
        except (OSError, http.client.HTTPException, ValueError, OverflowError) as exc:
            failures += 1
            print(f"  {exc}", flush=True)
        time.sleep(0.5)
    if failures:
        raise SystemExit(
            f"Could not fetch {failures} of {len(missing)} files. Run make fetch again to retry."
        )
    inputs()


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as exc:
        raise SystemExit(str(exc)) from None
    except KeyboardInterrupt:
        raise SystemExit("\nInterrupted. Run make fetch again to resume.")
