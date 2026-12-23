"""Read this project's big-endian 512-byte MiniSEED 2 records (NumPy only).

Read fixed headers and follow only their linked blockettes (1000 and 1001).
Return raw signed counts. No filtering, interpolation, response correction,
or trimming. Times are UTC seconds from midnight on the first record day.
QC is one row per segment.
"""

import struct
from datetime import date, timedelta
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
RECLEN = 512
_HEADER = struct.Struct(">6scx5s2s3s2s2H3Bx2H2h4Bi2H")
_FRAME = struct.Struct(">16I")
# Key = (control code, subcode), value = (difference count, bit width).
_STEIM2 = {
    (2, 1): (1, 30),
    (2, 2): (2, 15),
    (2, 3): (3, 10),
    (3, 0): (5, 6),
    (3, 1): (6, 5),
    (3, 2): (7, 4),
}
_STEIM1 = {2: struct.Struct(">2h"), 3: struct.Struct(">i")}
_FOUR_BYTES = struct.Struct(">4b")


def _unpack(record, start, encoding, frames, count):
    """Integrate from X0, skipping the inter-record difference D0."""
    x0, xn = struct.unpack_from(">ii", record, start + 4)
    diffs = []
    for base in range(start, start + 64 * frames, 64):
        words = _FRAME.unpack_from(record, base)
        control = words[0]
        if control >> 30 or (base == start and control >> 26):
            raise ValueError("nonzero control on a reserved header word")
        for i in range(3 if base == start else 1, 16):
            code = (control >> (30 - 2 * i)) & 3
            if code == 0:
                continue
            if code == 1:
                diffs.extend(_FOUR_BYTES.unpack_from(record, base + 4 * i))
            elif encoding == 10:
                diffs.extend(_STEIM1[code].unpack_from(record, base + 4 * i))
            else:
                word = words[i]
                shape = _STEIM2.get((code, word >> 30))
                if shape is None:
                    raise ValueError("invalid Steim2 subcode")
                n, bits = shape
                mask = (1 << bits) - 1
                sign = 1 << (bits - 1)
                for shift in range((n - 1) * bits, -1, -bits):
                    diffs.append((((word >> shift) & mask) ^ sign) - sign)
    if count == 0 or len(diffs) < count:
        raise ValueError(f"difference count {len(diffs)} < {count} or empty data")
    d0 = diffs[0]
    diffs[0] = x0
    # MiniSEED integers use wraparound arithmetic at 32 bits.
    samples = np.cumsum(np.asarray(diffs[:count], dtype=np.int32), dtype=np.int32)
    if int(samples[-1]) != xn:
        raise ValueError(f"reverse integration mismatch: decoded {samples[-1]}, expected {xn}")
    return samples, d0, len(diffs) - count


def _record(buf):
    (
        seq,
        kind,
        sta,
        loc,
        cha,
        net,
        year,
        doy,
        h,
        m,
        s,
        fraction,
        count,
        fact,
        mult,
        act,
        io,
        dq,
        nblock,
        correction,
        start,
        pos,
    ) = _HEADER.unpack_from(buf)
    if kind not in (b"D", b"R", b"Q", b"M") or not seq.isdigit():
        raise ValueError("unexpected fixed header or sequence number")
    seed = ".".join(v.decode("ascii").strip() for v in (net, sta, loc, cha))
    day = date(year, 1, 1) + timedelta(days=doy - 1)
    if day.year != year or h >= 24 or m >= 60 or s >= 60 or fraction >= 10000:
        raise ValueError("bad UTC stamp or unsupported leap second")
    if not fact or not mult or not (48 <= start < RECLEN and start % 64 == 0):
        raise ValueError("invalid data offset or unsupported sample rate")
    rate = float(fact if fact > 0 else -1 / fact) * (mult if mult > 0 else -1 / mult)
    blocks = {}
    for _ in range(nblock):
        if not (48 <= pos <= start - 8):
            raise ValueError("invalid blockette offset")
        tag, nxt = struct.unpack_from(">HH", buf, pos)
        if tag not in (1000, 1001) or tag in blocks:
            raise ValueError(f"unsupported or duplicate blockette {tag}")
        blocks[tag] = pos + 4
        pos = nxt
    if pos or 1000 not in blocks:
        raise ValueError("invalid blockette chain")
    encoding, order, exponent = struct.unpack_from(">BBB", buf, blocks[1000])
    if encoding not in (10, 11) or order != 1 or exponent != 9:
        raise ValueError("expected Steim1/2, big-endian, 512 bytes")
    tq, us, frames = None, 0, 0
    if 1001 in blocks:
        tq, us, frames = struct.unpack_from(">BbxB", buf, blocks[1001])
    capacity = (RECLEN - start) // 64
    if frames > capacity:
        raise ValueError("frame count exceeds record")
    # Fixed-header correction is 0.0001 s, bit 1 marks it already applied.
    applied = 0 if act & 2 else correction
    time_us = ((h * 60 + m) * 60 + s) * 1000000 + (fraction + applied) * 100 + us
    samples, d0, padding = _unpack(buf, start, encoding, frames or capacity, count)
    return (
        seed,
        day,
        time_us,
        rate,
        samples,
        int(seq),
        kind.decode(),
        encoding,
        act,
        io,
        dq,
        correction,
        applied,
        tq,
        us,
        d0,
        padding,
        frames,
    )


def read_with_quality(path):
    """Return raw segments and their quality records in matching order."""
    path = Path(path)
    first_day = None
    states = {}
    segments, rows = [], []

    def finish(state):
        values = np.concatenate(state["chunks"])
        start = state["start_us"] / 1e6
        rate = state["rate_hz"]
        segments.append((state["id"], start, rate, values))
        row = {
            key: v
            for key, v in state.items()
            if key not in ("chunks", "start_us", "qualities", "prev_end", "n", "last")
        }
        qs = state["qualities"]
        row.update(
            start_s=f"{start:.6f}",
            end_exclusive_s=f"{start + len(values) / rate:.6f}",
            n_samples=len(values),
            min_counts=int(values.min()),
            max_counts=int(values.max()),
            timing_quality_min=min(qs, default=""),
            timing_quality_max=max(qs, default=""),
        )
        rows.append(row)

    with path.open("rb") as file:
        index = 0
        while buf := file.read(RECLEN):
            index += 1
            try:
                if len(buf) != RECLEN:
                    raise ValueError("truncated record")
                (
                    seed,
                    day,
                    us,
                    rate,
                    x,
                    seq,
                    kind,
                    enc,
                    act,
                    io,
                    dq,
                    corr,
                    applied,
                    tq,
                    offset,
                    d0,
                    padding,
                    frames,
                ) = _record(buf)
            except (ValueError, struct.error) as exc:
                raise ValueError(f"{path.name} record {index}: {exc}") from exc
            if first_day is None:
                first_day = day
            us += (day - first_day).days * 86400000000
            st = states.get(seed)
            delta = 0 if st is None else us - st["prev_end"]
            # Distinguish actual gaps from clock rounding. Test both immediate
            # adjacency and accumulated drift relative to the segment origin.
            reason = "first"
            if st is not None:
                drift = us - (st["start_us"] + st["n"] * 1e6 / st["rate_hz"])
                if rate != st["rate_hz"]:
                    reason = "rate_change"
                elif abs(delta) >= 5e5 / rate:
                    reason = "overlap" if delta < 0 else "gap"
                elif abs(drift) >= 5e5 / rate:
                    reason = "clock_drift"
                else:
                    reason = ""
                if reason:
                    finish(st)
            if reason:
                st = states[seed] = dict(
                    file=path.name,
                    id=seed,
                    day0=first_day.isoformat(),
                    start_us=us,
                    rate_hz=rate,
                    boundary=reason,
                    boundary_jump_s=round(delta / 1e6, 6),
                    chunks=[],
                    n=0,
                    records=0,
                    seq_first=seq,
                    seq_last=seq,
                    seq_jumps=0,
                    quality=kind,
                    steim=enc - 9,
                    activity_or=0,
                    io_or=0,
                    data_quality_or=0,
                    clock_locked_records=0,
                    correction_records=0,
                    corrections_applied=0,
                    b1001_records=0,
                    qualities=[],
                    max_abs_b1001_us=0,
                    zero_frame_count=0,
                    max_abs_step_us=0,
                    max_abs_drift_us=0,
                    xn_verified=0,
                    d0_mismatches=0,
                    extra_differences=0,
                )
            else:
                st["max_abs_step_us"] = max(st["max_abs_step_us"], round(abs(delta), 4))
                st["max_abs_drift_us"] = max(st["max_abs_drift_us"], round(abs(drift), 4))
                st["seq_jumps"] += int(seq != st["seq_last"] % 999999 + 1)
                st["d0_mismatches"] += int((st["last"] + d0 - int(x[0])) % 2**32 != 0)
            st["seq_last"] = seq
            st["activity_or"] |= act
            st["io_or"] |= io
            st["data_quality_or"] |= dq
            st["clock_locked_records"] += bool(io & 32)
            st["correction_records"] += bool(corr)
            st["corrections_applied"] += bool(applied)
            if tq is not None:
                st["b1001_records"] += 1
                st["qualities"].append(tq)
                st["max_abs_b1001_us"] = max(st["max_abs_b1001_us"], abs(offset))
                st["zero_frame_count"] += frames == 0
            st["extra_differences"] += padding
            st["xn_verified"] += 1
            st["chunks"].append(x)
            st["n"] += len(x)
            st["records"] += 1
            st["prev_end"] = us + len(x) * 1e6 / rate
            st["last"] = int(x[-1])
    if not states:
        raise ValueError(f"empty file: {path}")
    for st in states.values():
        finish(st)
    return segments, rows


def read_stream(path):
    """Return (seed_id, UTC seconds, rate Hz, raw 1-D int32 array) per segment."""
    return read_with_quality(path)[0]
