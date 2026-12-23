# Map sources

## Figure 1

`receiver_geography.json` contains simplified country outlines, coastlines and
rivers from [Natural Earth](https://www.naturalearthdata.com/about/terms-of-use/)
at 1:50 million. These data are in the public domain. The JSON records the
two source URLs, coordinate order and simplification details.

The seismic sites use the [Seismological Survey of Serbia station register](https://seismo.gov.rs/Seizmoloske%20stanice_eng.htm),
transcribed in `data/rsz/stations.csv`. Each infrasound site is the
centroid of the selected sensors in the StationXML files in `data/pressure/`.
The map uses an azimuthal equidistant projection centered on the study reference
point. Station metadata retain their source terms.

## Figure 3a

The header of `regional_borders.csv` describes the Natural Earth country
outlines and gives the source URL.

## Figure 3e

`site_outlines.json` contains two outlines adapted from
[Map of Prva iskra by ImStevan](https://commons.wikimedia.org/wiki/File:Map_of_Prva_iskra.svg)
(via BBC). Map data © [OpenStreetMap contributors](https://www.openstreetmap.org/copyright)
under the [Open Database License](https://opendatacommons.org/licenses/odbl/1-0/).
The Wikimedia drawing, extracted outlines and adapted schematic in panel (e) are licensed
under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

Each outline starts with an x, y pair in the original drawing coordinates.
A pair following it is a line endpoint. Six numbers specify two control points
and the endpoint of a cubic Bézier curve. The plotting routine closes each
outline and adds the simplified river and road, labels, orientation arrow and
approximate scale. The site sketch is illustrative and supplies no coordinates
to the seismic fit.

We estimated the scale by matching road junctions in the drawing to a
Google Maps view of Barič accessed on 17 December 2026. One drawing unit
corresponded to about 2.26 pixels in that view, where the 500 ft (152.4 m)
scale bar spanned 202 pixels. This gives about 1.71 m per drawing unit.
