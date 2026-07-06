# Global Surface Geology — Era Choropleth (PostGIS reproduction)

Reproduces a global geologic-era surface map (after Peters & Husson 2017, *Geology*)
from source GSC "Generalized Geology of the World" data, in a PostgreSQL/PostGIS +
Python stack.

![all-era map](gsc_world_all.png)

## What it does

- Reads nine per-continent generalized-geology shapefiles (`rx*gen.shp`)
- Reprojects each to a common CRS and concatenates them into one global layer
- Bins the `ERA` attribute to Cenozoic / Mesozoic / Paleozoic / Precambrian, keeping
  compound spans, undivided Phanerozoic, and nulls as explicit residual classes
  rather than silently forcing them into a color
- Optionally loads the assembled layer into PostGIS with a GiST spatial index
- Renders publication-styled Equal-Earth choropleths: one all-era map plus four
  single-era "spotlight" maps

## Stack

GeoPandas, SQLAlchemy, Matplotlib, Shapely, PostgreSQL/PostGIS

## Data

GSC "Generalized Geology of the World: bedrock domains and major faults in GIS
format" (Chorlton, 2007, Geological Survey of Canada, Open File 5529). The nine
`rx*gen.shp` files live under `Arcview31/gen` in that package. Not redistributed
here — download from the GSC and point `GEN_DIR` at the `gen` folder.

## Usage

```bash
pip install geopandas sqlalchemy matplotlib shapely pyogrio
# edit GEN_DIR and OUT_DIR at the top of the script
python geology_era_choropleth.py
```

To also load the layer into PostGIS, set `LOAD_TO_POSTGIS = True` and adjust
`PG_URL` (uses a local `postgres` role and no hard-coded password — configure
credentials via `.pgpass` or environment).

## Notes and limitations

- This is a **surface-exposure** map: each polygon's era is the *youngest unit
  exposed at the surface*, not a rock-volume or thickness measure.
- Source scale is coarse (~1:35,000,000); it is suitable for global context and
  reproduction, not detailed regional work.
- Areas are computed in EPSG:8857 (Equal Earth).

## Reference

Peters, S.E. & Husson, J.M. (2017). Sediment cycling on continental and oceanic
crust. *Geology*, 45(4), 323–326.
