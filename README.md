# Reconstructing the 2026 explosion sequence at Barič (Serbia) from public seismic and infrasound records

Zarija Lukić, Tijana Prodanović and Dragana Ilić (2026) ·
[EarthArXiv preprint](https://doi.org/10.31223/X5B84S)

| [Read the summary](https://zarija.github.io/baric-2026/) | [Explore the recordings](https://zarija.github.io/baric-2026/viewer.html) | [Get the data](#get-the-data) | [Reproduce the results](#reproduce-the-study) |
|:---:|:---:|:---:|:---:|

We identify **five distinct explosive events and a likely sixth** at the
Prva Iskra factory in Barič, near Belgrade, on 12 December 2026. We use public
seismic and infrasound records to estimate the timing, relative locations
and blast yields of these events.

Five events can explain the ten prominent peaks on the Avala seismogram.
A single explosion can shake the ground twice. At Avala, seismic waves
traveling through rock arrived first. The slower pressure wave traveled
through the air and shook the ground again about 57 seconds later.

![Ten peaks on the Avala seismogram form five pairs about 57 seconds apart.](web/img/avala-en.svg)

*Each bracket pairs the seismic wave from one explosion with its later sound wave.
The orange dashed line marks when the seismic wave from the likely sixth event, B′, would have arrived.*

## Explore the data

The [viewer](https://zarija.github.io/baric-2026/viewer.html) includes 30 minutes of
ground motion at Divčibare (40 Hz) and pressure at Gura Zlata (20 Hz).
Choose **IZH1–4** for individual sensor recordings or **Figure 2 RMS** for
the one-second amplitudes in the paper. To compare the two pressure pulses,
select **D** and switch between 0.15–0.6 Hz and 1–5 Hz.
For [offline use](web/README.md), open `web/viewer.html` in a browser.
The [summary](https://zarija.github.io/baric-2026/) explains the study in English and Serbian.

The last two columns of the event table, `percent_B` and `TNT_t`, give the
rounded estimates in Table 1. The minimum and maximum columns show sensitivity
to selected analysis choices. They are not confidence limits. The locations
do not identify individual buildings, and the TNT equivalents describe blast
strength. The actual mass of material remains unknown.

## Get the data

The repository includes 66 inputs. Run the following command **once**
from the repository root to download the remaining 213 files. This step
requires only Make and Python 3.9 or later.

```sh
make fetch
```

The download (about 243 MB) took about 10 minutes in our test. If interrupted,
rerun `make fetch`. It checks existing files and requests only missing ones.
If a file fails its size or checksum test, move it aside before retrying.

The full recordings and responses come directly from Croatian, Hungarian,
Romanian and Austrian networks. See the
[input notes](data/README.md) for sources, licenses and attribution.

### Optional offline checks

- `make check-bundled` verifies the bundled inputs, six result tables and web pages.
- `python3 -B analysis/fetch.py --list` lists missing files and their download URLs.

## Reproduce the study

### Install the analysis packages once

We tested the analysis with Python 3.11 on macOS (arm64). The Makefile
uses the local environment automatically.

```sh
python3.11 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

### Run or repeat the analysis

After [downloading the data](#get-the-data) and installing the packages,
use the same command for the first run and after any code changes.

```sh
make
```

Each run works offline and takes a few minutes. `make` (equivalent to
`make verify`) verifies all 279 required inputs, regenerates the CSV tables
in `results/` and all six PDFs in `figures/`, then checks the results against
the paper.

For numerical results alone, run `make results`. If you only changed the
plotting code, run `.venv/bin/python -B run.py figures` to reuse the existing
tables. The [analysis guide](analysis/README.md) connects each figure and
table in the Fast Report and its supplement to the code that produces it.

## Citation

If you refer to our results or use this analysis in your work, please cite:

Lukić, Z. et al. (2026). *Reconstructing the 2026 explosion sequence at Barič (Serbia) from public seismic and infrasound records*. EarthArXiv. [https://doi.org/10.31223/X5B84S](https://doi.org/10.31223/X5B84S)
