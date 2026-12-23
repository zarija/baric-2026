# Input records and attribution

[inputs.csv](../inputs.csv) gives the source, byte count and SHA-256 of each
file. The `delivery` column records how to obtain it. The analysis requires
279 files. Another seven are optional checks on the chart measurements.

| Delivery | Files | Contents |
| --- | ---: | --- |
| `git` | 66 | 38 MiniSEED records, 11 StationXML files, 14 CSV tables, a GRIB2 subset and two map files in JSON |
| `provider` | 213 | 156 MiniSEED records and 57 StationXML files requested from the providers by `make fetch` |
| `local-chart` | 7 | Original RSZ daily GIFs, checked when present. The URLs rotate and no longer reliably identify the study date. |

The download step requests one file at a time. StationXML services generate
a new `<Created>` timestamp on export. If needed, the downloader restores
that field alone from `xml_created_utc` in the manifest. If a waveform file
does not match, the downloader requests 30 s more at each end and keeps only
the records in the study copy. An archive can return one record more or fewer
at the edge of the same window. The downloader saves a response only if the
resulting bytes match the original SHA-256. A changed instrument response,
revised waveform or different file encoding can prevent exact recovery even
when a provider still serves the requested time window.

## Seismic and pressure records

`seismic/` contains the initial Divčibare hour and the first 14 regional sites.
`additional/` contains nine more sites and overlapping Divčibare records
used for the sampling-rate and component checks. `controls/` contains ten
nights for those first 14 sites, 2–11 December 2026. The station inventories
for that test are shared across nights. Their `requests.csv` files retain the
individual data service queries and response digests.

`make fetch` creates `pressure/` and downloads MiniSEED and StationXML files
for the six arrays in Figure 1a.
Section S4 and Table S4 describe the arrivals assigned to Barič at Gura Zlata
(IZH), Bucovina (IBH) and Ploștina (IPH). Bearings drifted at Piszkéstető
(PSZI). We used Conrad (ICH) and Agigea (IGH) only for timing checks because
their reported sensitivities disagreed with the response stages.

For calibrated pressure, [wave_signals.py](../analysis/wave_signals.py)
requires agreement between the recorded and reported sampling rates and
checks that the response magnitude at the reference frequency differs from
the reported sensitivity by less than 0.1%. [air_check.py](../analysis/air_check.py)
compares the same IPH4 samples under two network codes (R1 and RO).
The primary Ploștina analysis uses IPH1–3. Neither the IPH4 comparison nor
the overlapping Divčibare records add an independent receiver.

Use the record headers for acquisition times in UTC. The manuscript uses CET.
The initial MN.DIVS BHZ record samples at 40 Hz despite the 20 Hz metadata.
Section S1 explains the timing cross-check against HHZ. The analysis retains
the observed sampling frequency and uses instrument counts for this trace.

### Redistribution review, 20 December 2026

Git includes selected time windows and station responses from MN and GE,
unchanged from the providers. For the remaining networks we could verify
access but found no explicit permission to republish both waveforms and
responses. The repository retains the requests and digests for these files.
An open access flag in StationXML describes access to an archive.

| Network and citation | Basis for distribution |
| --- | --- |
| MN · MedNet Project Partner Institutions (1990), [Mediterranean Very Broadband Seismographic Network](https://doi.org/10.13127/SD/FBBBTDTD6Q), INGV | [Dataset 15](https://data.ingv.it/dataset/15) lists both formats under an open license. [INGV policy §4.2.5](https://data.ingv.it/docs/implementation/) assigns [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) to raw data. |
| GE · GEOFON Data Centre (1993), [GEOFON Seismic Network](https://doi.org/10.14470/TR560404), GFZ Data Services | [Network license](https://geofon.gfz.de/doi/network/GE) specifies [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). |
| CR · [Croatian Seismograph Network](https://doi.org/10.7914/SN/CR) | Fetch from ORFEUS. [FDSN registration](https://fdsn.org/networks/detail/CR/) gives the network citation. |
| HU · [Hungarian national network](https://doi.org/10.14470/UH028726) and HN · [Hungarian infrasound network](https://doi.org/10.14470/UA114590) | Fetch from GEOFON, which lists rights as unknown for [HU](https://geofon.gfz.de/doi/network/HU) and [HN](https://geofon.gfz.de/doi/network/HN). |
| [RO](https://doi.org/10.7914/SN/RO), [R1](https://doi.org/10.7914/SN/R1) and [OE](https://doi.org/10.7914/SN/OE) | Fetch from [NIEP](https://infp.ro/index.php?i=eida) and the [Central and Eastern European Infrasound Network](https://www.ceein.eu/index.php?opt=download). |

We acknowledge the network operators, INGV, GEOFON, EarthScope Consortium,
ORFEUS/EIDA, NIEP and CEEIN for data access. Cite the networks used.
The [EIDA usage policy](https://www.orfeus-eu.org/data/eida/acknowledgements/)
also restricts commercial reuse of unaltered data obtained through EIDA.
Third-party terms apply independently of the software license.

## Charts and bulletins

We measured the [Seismological Survey of Serbia (RSZ) daily charts](https://www.seismo.gov.rs/Seizmogramil.htm)
for 12 December 2026, retrieved on 14 December. Git includes the measured
heights in `rsz/daily_heights.csv`. We could not verify a redistribution
license for the original graphics. Each series names the station and
zero-based baseline row. Count consecutive red pixels upward from that
row, including it, at each column. Row 159 is the primary trace, rows 158
and 160 test baseline sensitivity, and Avala row 131 checks the adjacent
trace. When an original GIF is present, `analysis/rsz.py` repeats these
measurements and requires exact agreement.

An independent digitization of the printed Avala trace is stored in
`rsz/statement_heights.csv`. To recover these heights independently, extract the
803 × 387 pixel embedded image from the [archived 12 December statement](http://web.archive.org/web/20261212092528/https://www.seismo.gov.rs/Eksplozija.pdf)
(PDF SHA-256 `49a47686573bcdb32afc59932b8f4ca85e3008c5468311abb2a5a858417fbe9e`).
In each zero-based column 71 through 802, count consecutive RGB (252, 0, 64)
pixels upward starting at row 159 inclusive. All 732 heights agree with the
daily chart. `analysis/avala.py` checks the agreement and derives peak
pairs from the daily profile.

In `rsz/`, `alerts.csv` gives the URLs and identifiers of four
[RSZ bulletins](https://www.seismo.gov.rs/Alerts/). `arrivals.csv` contains
100 transcribed arrival rows. `rsz_phase_fields.csv` retains the reported fields,
including magnitudes. Join using the alert identifier and row number.
`rsz_ledger.csv` records the [automatic list](https://www.seismo.gov.rs/Alerts/tableLat.php).
`solutions.csv` identifies the source of each catalog entry. The
[station register](https://seismo.gov.rs/Seizmoloske%20stanice_eng.htm) is
transcribed in `stations.csv`. Additional station coordinates and the KOME
proxy are documented in `analysis/stations.py`. The tables contain selected
facts transcribed and reorganized from public records, with agency names,
source links and identifiers retained. For the distinction between official
materials and database rights see [Serbia’s Copyright and Related Rights Act,
arts. 6 and 140b](https://www.paragraf.rs/propisi/zakon_o_autorskom_i_srodnim_pravima.html).
We consulted the RSZ bulletins,
station register and statement on 14 December and the catalogs on
14–15 December 2026. The two additional catalog entries in `solutions.csv`
credit INFP (48834) and the [U.S. Geological Survey](https://www.usgs.gov/information-policies-and-instructions/copyrights-and-credits)
(us7000u5tx).

Credit for `rsz/emsc.csv` and `seismic/emsc_phases.csv` goes to EMSC-CSEM
and the reporting agencies BEO, BUC and BUD. We selected and transcribed
26 phase observations from [event 2103299](https://www.emsc-csem.org/Earthquake_information/earthquake_data.php?id=2103299)
on 15 December 2026. [SeismicPortal terms](https://www.seismicportal.eu/terms.html)
cover data-service products under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The extracts contain factual observations from the HTML event table. We
claim no license to republish the website or database. The first file
supplies nearby phase picks for the timing comparison. The second supplies
starting times at TIM and AMBH. The BEO arrivals and RSZ bulletins overlap
in their observations.

## Atmosphere and maps

`atmosphere/gfs.grib2` is the archived 03 UTC forecast from the 00 UTC
[NOAA GFS](https://nomads.ncep.noaa.gov/) cycle on 12 December. The query
in the manifest describes the requested 0.25° subset. `analysis/weather.py`
checks the field definitions, levels, forecast lead and grid, then projects
the winds at 44.75° N, 20.25° E toward AVAS and IZH. The profile supplies
propagation context. It cannot identify the path of either pressure arrival.
The subset comes from NOAA/NCEP under the [National Weather Service public
domain terms](https://www.weather.gov/disclaimer). The analysis is independent
and carries no NOAA endorsement.

[Map credits and adaptation details](geography/README.md) cover the receiver
maps in Figures 1 and 3a and the site sketch in Figure 3e.
See the [yield guide](../analysis/yields/README.md) for the small numerical
selections from Gitterman and Booth. No source publications are bundled.
