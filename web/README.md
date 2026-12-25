# Public pages

The [summary](https://zarija.github.io/baric-2026/) explains the study for a
general audience in English (`index.html`) and Serbian (`sr.html`). The
[waveform viewer](https://zarija.github.io/baric-2026/viewer.html)
(`viewer.html`) shows the recordings. All three pages also work offline from
this folder and require no installation.

The tab icon `img/icon.svg` is drawn by hand (unlike the other pictures, it
does not come from `pictures.py`). `img/icon-180.png` is the same icon for
phone home screens, so update both together.

## Summary in two languages

The two summary pages share `site.css` and the pictures in `img/`. They restate
the article and add no results. Edit the text in `index.html` and
`sr.html` together. [check.py](check.py) compares both event tables with
`results/events.csv` and confirms that every page loads only files from this
folder. [pictures.py](pictures.py) draws each picture in both languages from
the inputs of Figures 1–3. Its `LABELS` hold the words.

## Reading the records

- **Divčibare** opens on the original vertical trace. Select the north–south
  or east–west component to see the other two channels. All three retain the
  signed instrument counts and sample times at 40 Hz.
- **Gura Zlata** opens on the four-sensor pressure waveform at 20 Hz, aligned
  using B's late arrival. Choose **IZH1**, **IZH2**, **IZH3** or **IZH4**
  for an individual unfiltered recording. The frequency menu applies to
  calibrated pressure and RMS. Select **D** and compare the early and late
  pulses at 0.15–0.6 Hz and 1–5 Hz.
- **Figure 2 RMS** shows the one-second root mean square amplitudes from
  Figure 2b–c. Clear the checkbox to restore your previous selections at the
  same zoom. The menu also offers filtered vertical traces, including the
  5–13 Hz band used to examine B′ in Figure S1. Clear **Event markers** to
  hide the timing guides.

**Full 30 min** uses a shared clock from 03:35 to 04:05 CET on 12 December 2026.
In the Fast Report, the clock in Figure 2c starts 11 minutes later than in 2b.

Select A, B, B′, C, D or E to align the two traces by their timing guides.
Each panel spans 70 seconds, from 45 seconds before its guide to 25 seconds
after, with its own local timestamps. The seismic guide at Divčibare lines up
with the later pressure guide at Gura Zlata. Both pressure guides mark window
centers, which can differ from the nearby RMS maxima. B′ has a predicted
pressure arrival only.

Drag across a trace to zoom and point or tap to read the nearest sample
on each trace. At wide zoom, each screen column preserves the minimum and
maximum in time order. With the chart focused, use + and − to zoom, the
arrow keys to pan and 0 to reset.

## Full-resolution pressure

The [Romanian Seismic Network](https://doi.org/10.7914/SN/RO), operated by
the National Institute for Earth Physics (NIEP), provides the recordings
through [CEEIN](https://www.ceein.eu/index.php?opt=download). The viewer
includes 02:35–03:05 UTC on 12 December 2026 from RO.IZH1–4, channel BDF.

- **IZH1–4** each retain all 36,000 original signed samples in instrument counts.
- **B early alignment** and **B late alignment** show signed pressure in Pa
  at 20 Hz. Each beam time-aligns and averages the four calibrated traces.
  As in Figure S3, we fit the delays separately for B's two arrivals at
  1–5 Hz and use each alignment across the whole record and all three bands.
  Choose the corresponding alignment when inspecting each pulse.
- **1 s RMS** takes the median of the four sensors' one-second RMS amplitudes
  after filtering each calibrated recording. The 0.15–5 Hz band reproduces
  Figure 2c.

## Optional export

The bundled pages are ready to open. Scientific builds leave them unchanged.
To regenerate the viewer data and the pictures after
[reproducing the study](../README.md#reproduce-the-study), run this command
from the repository root.

```sh
.venv/bin/python -B run.py web
```

The export writes `web/figure2.js` with signed 32-bit integers for the
original counts and 32-bit floats for processed values. It then redraws the
pictures in `web/img/`. The analysis uses
the [full provider files](../data/README.md) independently of these excerpts.
