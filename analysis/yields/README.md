# Blast yield calculations

Run `make results` from the repository root to generate the tables in
`results/yields/`. The calculations use pressure and seismic recordings, the
RSZ catalog and four generated tables (`chart_primary`, `station_pairs`,
`station_magnitudes` and `regional_channels`). Periods are in seconds, pressures
in pascals and blast yields in tons of TNT equivalent. `Bprime` denotes B′.

## Table 1

The last two columns of [events.csv](../../results/events.csv) give the
estimates in the Fast Report. The same columns are in `event_yields.csv`.

- `percent_B` is the median of the projection and RMS yield ratios at the
  reference exponent (β ≈ 1.23), rounded to the nearest whole percent.
  B is 100% by definition.
- `TNT_t` is the median of the three pressure-based yield estimates for B.
  For each smaller event, take the median of all six products of those three
  estimates and the two seismic yield ratios. Round only the final median to
  one significant figure. Multiplying the printed values can give a different
  result.

The minimum and maximum columns retain the spread across these choices.
In `event_yields.csv`, the `beta_range` columns also vary the exponent from
1 to 1.5. These ranges describe sensitivity to selected assumptions. They
do not quantify the uncertainty in the absolute calibration.

## Section 4 · B’s share from pressure amplitudes

In `pressure_shares.csv`, the B row gives 72% of the five-event yield in
`stronger_fraction` and 65% in `early_fraction`. Compare these with
`without_Bprime_B_fraction` in `relative_scenarios.csv` at β ≈ 1.23.
B′ has no separate pressure measurement. This check leaves Table 1 unchanged.

At Gura Zlata, `pressure.py` removes each sensor’s response at 0.1–3 Hz
(half-cosine transitions at 0.08–0.1 and 3–3.6 Hz). For each arrival it
measures peak-to-peak pressure in a 20 s window centered on `early_CET`
or `late_CET`, then takes the median across the four sensors. The later
arrival is stronger for all five events.

At a common distance and assuming similar atmospheric propagation,
[Whitaker (1995)](https://www.osti.gov/servlets/purl/760050#page=5) gives
`W_X / W_B = (P_X / P_B)^(1/0.68)`. For each choice of arrival, divide each
yield ratio by the sum of all five ratios, including B, to obtain the
event’s fraction of the total. This comparison uses no absolute yield for B.

## Supporting calculations

| Report | Files and interpretation |
| --- | --- |
| Section S4, Figure S3 | `pressure_picks.csv` records beam peaks and periods. `response` denotes the 0.15–5 Hz analysis. `extended` moves the lower taper to 0.05–0.08 Hz. `extended_positive` retains the positive swing at Bucovina (IBH). `omit_sensor` retains the original alignment. `pressure_directions.csv` compares detection and low-frequency fits. |
| Table S5 | `pressure_comparisons.csv` applies three conversions to the same mean period. The first four rows reproduce the table. Only the first three use all three arrays and the standard passband. Their `W_S_t` values supply B's estimates in Table 1. |
| Section S5, Table S6 | `relative_scenarios.csv` gives amplitude and yield ratios, B's share and the effect of omitting B′. `relative_magnitudes.csv` gives the bulletin comparison. `relative_sampling.csv` gives station resampling intervals. |
| Section S5, event D | `relative_channels.csv` includes the matched channels and two three-component records for D. `relative_delays.csv` compares early and late motion at Moldovița. `relative_exclusions.csv` repeats the magnitude calculation without Moldovița and Vršac. |

An additional [pressure overlap check](../../results/yields/pressure_overlap.csv)
compares the 20 s peak at `center_CET` with peaks in 10 s windows centered
40, 30 and 20 s before `first_center_CET`, even for the late Gura Zlata
(IZH) arrival. Each peak is divided by the largest absolute pressure on that
beam across both control intervals.

The five near-source impulse equivalents and eleven periods in `paper.py`
come from [Gitterman (2010), Tables 2 and 4](https://www.ldeo.columbia.edu/res/pi/Monitoring/Doc/Srr_2010/PAPERS/07-06.PDF).
The two weights in `relative.py` are the Spadeadam and Buncefield entries
from [Booth (2009)](https://nora.nerc.ac.uk/id/eprint/8570/). Only their
logarithmic slope enters the relative estimates. The separate
`absolute_magnitude_check()` prints the extrapolation to B and Toulouse
for comparison. It does not enter Table 1.
