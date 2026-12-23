# Barič waveforms

Open `index.html` directly in a browser. The page needs `viewer.css`,
`viewer.js` and `figure2.js` in the same directory. These four files work
offline or on a static web host.

## Reading the records

- **Divčibare** opens on the original vertical trace. Select the north–south
  or east–west component to see the other two channels. All three retain the
  signed instrument counts and sample times at 40 Hz.
- **Gura Zlata** shows the median of four one-second RMS pressure measurements.
  Run `make fetch` to download the individual 20 Hz recordings, listed in the
  [data inventory](../data/README.md).
- **1 s RMS** shows the one-second root mean square amplitudes from
  Figure 2b–c. Clear the checkbox to restore your previous waveform at the
  same zoom. The menu also offers filtered vertical traces, including the
  5–13 Hz band used to examine B′ in Figure S1. Clear **Event markers** to
  hide the timing guides.

**Full 30 min** uses a shared clock from 03:35 to 04:05 CET on 12 December 2026.
In the Fast Report, the clock in Figure 2c starts 11 minutes later than in 2b.

Select A, B, B′, C, D or E to align the two traces by their timing guides.
Each panel shows a different 20-second interval beginning five seconds before
the guide, with its own local timestamps. The guides use seismic arrival estimates at
Divčibare and the centers of the late pressure windows at Gura Zlata. The
nearby RMS maxima marked in Figure 2 can differ from these times.
For B, zoom out twice to see the earlier pressure pulse as well. The Gura Zlata
guide for B′ is a prediction.

Drag across a trace to zoom and point or tap to read the nearest sample
on each trace. At wide zoom, each screen column preserves the minimum and
maximum in time order. With the chart focused, use + and − to zoom, the
arrow keys to pan and 0 to reset.

## Optional viewer export

The bundled viewer is ready to open. Scientific builds leave it unchanged.
To regenerate the display data after [reproducing the study](../README.md#reproduce-the-study),
run this command from the repository root.

```sh
.venv/bin/python -B run.py web
```

The export writes `web/figure2.js` with signed 32-bit integers for the
original counts and 32-bit floats for processed values.

Permission to redistribute individual pressure recordings remains unverified,
so the page contains only their one-second median. Only the four static files
listed above are needed for the public site.
