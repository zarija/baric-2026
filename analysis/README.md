# Analysis guide

The README covers [data retrieval](../README.md#get-the-data) and
[running the analysis](../README.md#reproduce-the-study).

The repository includes the six CSV tables linked below. A full run recreates
them and writes intermediate measurements and sensitivity tests to `results/`.
File names in this guide are relative to that directory unless otherwise indicated.

## Following the calculations

Start with the question of interest. [run.py](../run.py) lists the build
order and [summary.py](summary.py) assembles the final event table.

| Question | Where to start |
| --- | --- |
| How many events, and when? | [reproduce.py](reproduce.py) compares the bulletin picks and waveform matches. Its `waveforms()` function searches with B first, then checks the C–D interval directly. [avala.py](avala.py) measures the paired peaks on the daily chart. |
| What supports B′? | [bands.py](bands.py) tests the Divčibare waveform across frequency bands. [recovery.py](recovery.py) checks whether the initial search could have missed a weak signal after B. [public_check.py](regional/public_check.py) measures the regional repeat. [control_check.py](regional/control_check.py) and [additional_check.py](regional/additional_check.py) test it on earlier nights and at other stations. |
| Where were the events relative to B? | Follow `measure()`, `station_lags()` and `fit()` in [regional.py](regional/regional.py) from individual components to station lags and positions. [airwave_comparison.py](regional/airwave_comparison.py) checks those positions against airwave delays. |
| How large were the events? | [yields/paper.py](yields/paper.py) combines B's pressure-period estimate with [relative seismic yields](yields/relative.py). The [yield guide](yields/README.md) separates the reported estimates from the cross-checks. |

## Clocks and lags

[study_inputs.py](study_inputs.py) sets the time origin at 03:10 CET
(`T0`), the same instant as 02:10 UTC (`T0_UTC`). Both clocks count
seconds from their own midnight. Subtract the matching origin to get
elapsed seconds. B's estimated origin time of 03:40:37.7 CET is 1,837.7 s
after `T0` (`B_AFTER_T0`). The interval between events is independent of
time zone. In [arrays.py](arrays.py), subtracting `B_AFTER_T0` and the
event's lag from the arrival time gives the atmospheric travel time.

The initial scan searches the full usable record. The approximate lags
in `SEARCH_CENTERS` label the peaks afterward and guide targeted ±4 s
searches. `CD_SEARCH_CENTER` serves the same purpose for the direct C–D
comparison. The measured Divčibare lags (`DIVS_LAGS`) set targets for later tests.
[verify.py](verify.py) checks them against the regenerated chronology.

## Modules and output tables

`build_chronology()` in [history.py](history.py) creates `chronology.csv` for A–E from the
Divčibare matches. [reproduce.py](reproduce.py) adds bulletin statistics,
pressure lags and array checks in `summarize_evidence()`. [study_inputs.py](study_inputs.py)
combines those A–E lags with the regional B′ lag for Table 1 and Figure 3f.

The last column omits `.csv`. An asterisk groups related tables.

| Module | Calculation | Tables in `results/` |
| --- | --- | --- |
| [arrays.py](arrays.py), [air_check.py](air_check.py) | Fit pressure arrivals and screen additional arrays and sensors. | `array_*`, `seismic/air_*` |
| [izh_geometry.py](izh_geometry.py), [pressure_repeat.py](pressure_repeat.py) | Test sensor coordinates and recovery of a possible B′ at Gura Zlata. | `izh_geometry_rounding`, `pressure_repeat` |
| [station_checks.py](station_checks.py) | Supply bulletin picks and origins to the waveform search, then test Divčibare matches. | `origins`, `pairs`, `station_*` |
| [reproduce.py](reproduce.py) | Run the timing stage, check the C–D interval and complete the chronology. | `waveform_peaks`, `controls`, `tolerance`, `intermediate`, `interval_check`, `chronology` |
| [history.py](history.py) | Assign A–E, compare amplitude windows and repeat the search with E. | `chronology`, `group_windows`, `alternate_template` |
| [recovery.py](recovery.py), [bands.py](bands.py) | Inject weak signals and vary the Divčibare passband. | `recovery*`, `divs_band_*`, `divs_paired_injections` |
| [rsz.py](rsz.py), [delays.py](delays.py) | Check chart timing against Divčibare and measure delayed arrivals. | `divs_bins`, `divs_clock`, `chart_primary`, `delay_*` |
| [packets.py](packets.py) | Match chart profiles and fit excess lags against bearing. | `packet_*` |
| [avala.py](avala.py) | Pair peaks at Avala and Divčibare. Fit travel times from `origins`, `chart_primary` and `station_pairs`. | `avala_*`, `divs_pairs` |
| [public_check.py](regional/public_check.py), [control_check.py](regional/control_check.py), [additional_check.py](regional/additional_check.py) | Measure the regional repeat and test it on other nights and stations. | `seismic/public_*`, `seismic/control_*`, `seismic/additional_*` |
| [divs_compare.py](regional/divs_compare.py) | Check overlapping Divčibare records and compare components. | `seismic/divs_*` |
| [regional.py](regional/regional.py), [airwave_comparison.py](regional/airwave_comparison.py) | Fit relative positions and predict the airwave delays. | `regional_*`, `airwave_check` |
| [pressure.py](yields/pressure.py), [relative.py](yields/relative.py), [paper.py](yields/paper.py) | Estimate B's yield from pressure periods and apply seismic yield ratios to the smaller events. | `yields/pressure_*`, `yields/relative_*`, `yields/event_yields` |
| [weather.py](weather.py), [stations.py](stations.py) | Calculate effective sound speeds and assemble the seismic inventory. | `atmosphere`, `stations` |
| [summary.py](summary.py) | Assemble Table 1 and compare B′ across station groups. | `events`, `coincidences`, `repeat` |

[mseed_local.py](mseed_local.py) reads MiniSEED and [followup_records.py](regional/followup_records.py)
loads regional records. [wave_signals.py](wave_signals.py) filters traces
and calibrates pressure. [derive.py](derive.py) measures correlations.
[site_geometry.py](site_geometry.py) supplies distances and bearings.
[result_tables.py](result_tables.py) and [yields/output.py](yields/output.py)
write CSV rows.

## Tables and measurements

### Table 1 and Section S1 · Event timing

[events.csv](../results/events.csv) combines the origin of B from seven
nearby stations, waveform lags, regional location fits and yield estimates.
`study_inputs.py` adds the measured lags to B's origin before rounding the
clock times. Figure 3f subtracts A's lag before rounding the elapsed times.
Subtracting the printed clock times can differ by one second.

- [stations.csv](../results/stations.csv) lists the 54 seismic stations. Filter
  `kind=bulletin` for 24 stations used only for bulletin picks. The `picks`
  column lists the events. ME.KOME uses the coordinates of Z6.KOME at
  Bakovići only for distance and azimuth. For the six infrasound arrays
  in Figure 1a, see `array_geometry.csv` and `seismic/air_controls.csv`.
- For Table S1, read the Divčibare lags from `chronology.csv` (`offset_s`),
  the Gura Zlata and Bucovina lags from the two `B_template_lag_s` columns
  and the bulletin statistics from `paper_RSZ_*`. The latter use all
  paired stations for A and E and stations within 100 km for D.
  For D minus C, use `unrestricted_difference_s` in `interval_check.csv`
  to distinguish the independent measurements from the targeted match.
- `origins.csv` and `avala_origins.csv` separate the reference-speed origin
  from the free-speed fit. `avala_air.csv` gives the five-station airwave
  fit. `avala_pairs.csv` and `avala_sensitivity.csv` document the chart
  picks. `divs_pairs.csv` gives the corresponding digital picks, delays
  and their spread over 40 alignments of the one-second bins. The late
  signal for A remains tentative.

### Section S2 and Table S2 · Evidence for B′

The two initial groups (`CR_MK` and `regional_HHZ`) both peak at +53.975 s
in `seismic/public_targets.csv` for the 16 s template at 5–13 Hz. The
additional nine stations test this fixed lag.

| Comparison | File and fields |
| --- | --- |
| Initial 14 stations and ten control nights | `seismic/control_summary.csv`, `group=all_14`, compare `event_r` with `max_control_r` |
| Nine additional stations and local background | `seismic/additional_fixed.csv`, `set=all_nine`, compare `r` with `background_max` |
| Divčibare waveform, frequency and template length | `seismic/divs_repeat.csv`, `repeat.csv`, `divs_band_edges.csv`, `divs_band_variance.csv` |
| Recovery of injected signals and coincident matches | `recovery.csv`, `recovery_gate.csv`, `divs_paired_injections.csv`, `coincidences.csv` |

In `recovery_gate.csv`, select `period=after_B`, `shape=A`, `grid_shift_s=0`
and `A_scale=1.0`. The search missed all ten injected copies of A with
or without the RMS threshold. This tests detectability after B.

For the 16 s comparison in Section 2, read `r_fixed_54s` in
`divs_band_edges.csv`. The 1–9 Hz trace uses the cosine taper (`cos`, 0.10)
and the 5–13 Hz trace uses the Butterworth filter (`but`, 0.65).

### Section S3 and Table S3 · Relative locations

[regional_stations.csv](../results/regional_stations.csv) records the lags
and reasons for exclusion. Select `selection=nominal`, `included=1` for the
fitted observations. [regional_fits.csv](../results/regional_fits.csv)
gives Table S3 for `selection=nominal`, `variant=base`. The `omit_*` rows
give single-station omissions. The `loo_*` columns compare prediction
errors in milliseconds for a source at B and a free location. Both fitted
components are retained even where Table 1 gives only the direction west
because the north–south separation of C and D is unresolved.

For the 26 ms spread in B′ arrival intervals, select `event=Bprime`,
`selection=all40`, `included=1` in `regional_stations.csv` and subtract the
smallest `lag_s` from the largest across the five stations.

[regional_sensitivity.csv](../results/regional_sensitivity.csv) separates
changes in lag measurements from changes in the station set. Compare
`common_reference` with `common_variant` at shared stations, then compare
with `variant` using all qualifying stations. The order of `lags_s` follows
`sites`. For the 203 ms shift at Drenovci (CR.MK62), select `event=C`,
`selection=all50`, `variant=short`. The two windows are 5 s and 2.5 s.

For Figure 3c, select `nominal` in `airwave_check.csv` with both speeds
set to 340 m/s. This fit holds the seismic locations fixed and estimates
one common offset. The underlying observations are in `delay_pixels.csv`
and `delay_waveforms.csv`. Additional free fits and station omissions are
in `packet_fits.csv` and `packet_omissions.csv`.

### Sections 4, S4–S5 and Tables S4–S6 · Pressure and yields

For Table S4, filter `array_packets.csv` to `hypothesis=B` and `primary=1`.
The four rows cover two arrivals at Gura Zlata and one each at Bucovina
and Ploștina. `conditional_path_m_s` is range divided by travel time.
`trace_m_s` is the apparent speed across the array.

At Gura Zlata, [izh_geometry.py](izh_geometry.py) refits the measured delays
for 10,000 possible sensor layouts within the rounding of the published
coordinates (±0.00005° per coordinate). In `izh_geometry_rounding.csv`,
`within_12deg` counts the layouts that pass the bearing criterion. Both
arrivals must pass. The early arrivals of C and D pass in all layouts,
but the late arrivals fall outside 12° in 24.7% and 16.8%, respectively.
For B, the 5th–95th percentiles of trace speed are 388–417 m/s (early)
and 350–377 m/s (late). These ranges describe sensitivity to assumed
rounding alone. The fractions do not estimate detection probabilities.

The [yield guide](yields/README.md) traces the pressure periods in Table S5
and seismic estimates in Table S6 through to the rounded medians in Table 1.
For the separate amplitude check in Section 4, see the B row in
`yields/pressure_shares.csv` (generated by `make results`).
The [pressure overlap check](../results/yields/pressure_overlap.csv) compares
each peak with three windows before the first arrival at that array.

## Figures

All six PDFs are generated directly in `figures/` using the shared
[figure styles](plots/figure_style.py).

| Figure | PDF | Generator and content |
| --- | --- | --- |
| 1 | `receivers.pdf` | [receivers.py](plots/receivers.py) maps the regional and local receivers. |
| 2 | `chronology.pdf` | [chronology.py](plots/chronology.py) combines the Avala chart with one-second RMS amplitudes at Divčibare and Gura Zlata. |
| 3 | `locations.pdf` | [location_figure.py](regional/location_figure.py) combines the location fits with the site sketch and timeline from [sequence.py](plots/sequence.py). The sketch provides scale only. |
| S1 | `repeat.pdf` | [bprime.py](plots/bprime.py) uses [repeat_signals.py](repeat_signals.py) for the waveform comparison alongside the correlation scans. |
| S2 | `positions.pdf` | [location_figure.py](regional/location_figure.py) shows the effects of omitting stations or frequency bands. |
| S3 | `pulse-comparison.pdf` | [pulse_comparison.py](plots/pulse_comparison.py) displays the pressure pulses and period picks. |

## Running individual steps

Use the repository root. The Makefile selects `.venv/bin/python` if present.
Override it with `make verify PYTHON=/path/to/python`. Leave Python assertions
enabled. [run.py](../run.py) lists the scripts in execution order.
`VERBOSE=1 make verify` prints their individual outputs.

| Command | What it does |
| --- | --- |
| `make check-bundled` | Verify the bundled inputs, published tables and viewer without downloads. |
| `make fetch` | [fetch.py](fetch.py) retrieves missing provider files and verifies checksums against `inputs.csv`. |
| `make results` | Check inputs and regenerate all numerical tables, including control nights and sensitivity tests. |
| `make figures` | Run the numerical steps and generate all six figures. |
| `.venv/bin/python -B run.py figures` | Replot from a completed numerical build with the input files in place. |
| `make` or `make verify` | Rebuild tables and figures offline and check the results against the report. |
| `make check` | Check an existing full build without recalculating it. |

[verify.py](verify.py) defines the numerical tolerances and PDF checks.
Scientific builds leave the [viewer data](../web/README.md) unchanged.
Use `.venv/bin/python -B run.py web` after `make results` to regenerate them.

## Additional location checks

The `all30` through `all60` fits use correlation thresholds from 0.30
to 0.60 without manual exclusions. `constant_6` uses 6 km/s at all distances.

`regional/regional.py` rounds correlations to 0.001 and lags to 0.1 ms
before selection and fitting. `regional_precision.csv` compares the rounded
and full-precision measurements in 174 tests. Of these, 148 have enough
stations for a fit. Rounding shifts the six positions reported in Table S3
(`selection=nominal`, `variant=base`) by at most 0.17 m.

One test changes the station set. For C with `all40`, `short`, a correlation
at MK45 rounds up to 0.400. Keeping full precision excludes MK45 and changes
the distance from 1,008 m to 790 m. The separate nine-station fit with
`nominal`, `short` gives 787 m either way.
