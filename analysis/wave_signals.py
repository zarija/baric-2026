"""Prepare downloaded Barič waveforms and evaluate pressure instrument responses."""

import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from types import MappingProxyType

import numpy as np
from scipy import signal
from scipy.fft import irfft, rfft, rfftfreq

import mseed_local
from study_inputs import CET_OFFSET, T0, T0_UTC

# Outer stopband and inner passband corners, in ascending frequency (Hz).
BANDS = MappingProxyType(
    {
        "wide": (0.10, 0.15, 5.0, 6.0),
        "low": (0.08, 0.10, 1.0, 1.2),
        "ground": (0.65, 1.0, 9.0, 11.0),
        "extended": (0.05, 0.08, 5.0, 6.0),
    }
)


def butter_bandpass(samples, rate, low, high):
    """Fourth-order Butterworth bandpass in Hz, applied forward and backward."""
    sos = signal.butter(4, [low, high], fs=rate, btype="bandpass", output="sos")
    return signal.sosfiltfilt(sos, samples)


def rms(x, axis=-1):
    """Root mean square over the sample axis of one or more traces."""
    return np.sqrt(np.mean(np.square(x), axis=axis))


def study_window(raw, start_utc, rate, seconds):
    """Cut at the sample nearest T0. Return the remaining offset in seconds."""
    first = max(0, round((T0_UTC - start_utc) * rate))
    offset = start_utc + first / rate + CET_OFFSET - T0
    window = raw[first : first + seconds * rate]
    if len(window) != seconds * rate or abs(offset) >= 1 / rate:
        raise ValueError("Incomplete or misaligned study window")
    return window, offset


def epoch(node):
    """Require coverage throughout the 02:10–04:00 UTC study interval."""

    def utc(value):
        t = datetime.fromisoformat(value.replace("Z", "+00:00"))
        return t.replace(tzinfo=timezone.utc) if t.tzinfo is None else t.astimezone(timezone.utc)

    first, last = node.get("startDate"), node.get("endDate")
    return (not first or utc(first) <= utc("2026-12-12T02:10:00Z")) and (
        not last or utc(last) >= utc("2026-12-12T04:00:00Z")
    )


def channel(path, seedid):
    """Select the unique StationXML response covering this channel and interval."""
    net, sta, loc, code = seedid.split(".")
    root = ET.parse(path).getroot()
    for elem in root.iter():
        elem.tag = elem.tag.split("}")[-1]
    (match,) = [
        ch
        for network in root.findall("Network")
        if network.get("code") == net and epoch(network)
        for station in network.findall("Station")
        if station.get("code") == sta and epoch(station)
        for ch in station.findall("Channel")
        if ch.get("code") == code and ch.get("locationCode", "") == loc and epoch(ch)
    ]
    return match


def transfer(c, freq):
    """Evaluate the recorded pressure channel stages only, on positive frequencies."""
    w = 2j * np.pi * freq
    response = np.ones_like(w, dtype=complex)
    for stage in c.findall("Response/Stage"):
        response *= float(stage.findtext("StageGain/Value"))
        elem = stage[0]
        if elem.tag == "PolesZeros":
            assert elem.findtext("PzTransferFunctionType") == "LAPLACE (RADIANS/SECOND)"
            response *= float(elem.findtext("NormalizationFactor"))
            for tag in ("Zero", "Pole"):
                for item in elem.findall(tag):
                    root = complex(float(item.findtext("Real")), float(item.findtext("Imaginary")))
                    if tag == "Zero":
                        response *= w - root
                    else:
                        response /= w - root
        elif elem.tag == "FIR":
            assert elem.findtext("Symmetry") == "NONE"
            coeff = np.array([float(v.text) for v in elem.findall("NumeratorCoefficient")])
            rate = float(stage.findtext("Decimation/InputSampleRate"))
            delay = float(stage.findtext("Decimation/Correction"))
            response *= signal.freqz(coeff, worN=freq, fs=rate)[1] * np.exp(w * delay)
        elif elem.tag == "Coefficients":
            assert not elem.findall("Numerator") and not elem.findall("Denominator")
        else:
            raise ValueError("Unexpected stage: " + elem.tag)
    return response


def read_observation(path, seconds, *, pressure):
    """Read one continuous study channel and verify its timing and metadata.

    Pressure channels require a response calibrated in pascals. DIVS is kept
    in counts because its StationXML and recording rates disagree.
    """
    ((sid, start, hz, raw),), (quality,) = mseed_local.read_with_quality(path)
    rate = int(hz)
    if (
        hz != rate
        or quality["day0"] != "2026-12-12"
        or quality["xn_verified"] != quality["records"]
        or quality["max_abs_step_us"] > 2
    ):
        raise ValueError(f"Check record timing and sample integrity for {sid}")
    samples, offset = study_window(raw, start, rate, seconds)
    ch = channel(path.with_suffix(".xml"), sid)
    if pressure:
        gain = ch.find("Response/InstrumentSensitivity")
        reference = np.array([float(gain.findtext("Frequency"))])
        ratio = abs(transfer(ch, reference)[0]) / float(gain.findtext("Value"))
        if (
            gain.findtext("InputUnits/Name").upper() != "PA"
            or rate != float(ch.findtext("SampleRate"))
            or not abs(ratio - 1) < 0.001
        ):
            raise ValueError(f"Check pressure calibration for {sid}")
    return sid, samples, rate, offset, ch, quality


def rectify(y, fs, band, c=None):
    """Taper 30 s at each end, bandpass, and optionally remove the sensor response.

    Use a named band or pass four corner frequencies directly for sensitivity tests.
    """
    lower, low, high, upper = BANDS[band] if isinstance(band, str) else band
    freq = rfftfreq(len(y), 1 / fs)
    data = signal.detrend(y.astype(float), type="linear")
    data *= signal.windows.tukey(len(y), 60 * fs / (len(y) - 1))

    # Invert only inside the taper's support, excluding zero frequency.
    keep = (freq > lower) & (freq < upper)
    f = freq[keep]
    ramp = np.minimum((f - lower) / (low - lower), (upper - f) / (upper - high))
    taper = 0.5 - 0.5 * np.cos(np.pi * np.clip(ramp, 0, 1))
    spectrum = np.zeros(len(freq), complex)
    spectrum[keep] = rfft(data)[keep] * taper
    if c is not None:
        spectrum[keep] /= transfer(c, f)
    return irfft(spectrum, n=len(y))
