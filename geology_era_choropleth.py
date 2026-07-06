"""
Global Surface Geology - Era Choropleth (PostGIS reproduction)

Reproduces a global geologic-era surface map (after Peters & Husson 2017, Geology)
from source GSC "Generalized Geology of the World" data (Chorlton 2007, GSC Open
File 5529), in a PostgreSQL/PostGIS + Python stack.

Pipeline:
  1. Read nine per-continent generalized-geology shapefiles (rx*gen.shp)
  2. Reproject each to a common CRS and concatenate to one global layer
  3. Bin the ERA attribute to Cenozoic / Mesozoic / Paleozoic / Precambrian
     (plus explicit residual classes, kept honest rather than hidden)
  4. (optional) Load to PostGIS with a spatial index
  5. Render publication-styled Equal-Earth choropleths: one all-era map plus
     four single-era "spotlight" maps

Note: this is a SURFACE-EXPOSURE map - each polygon's era is the youngest unit
exposed at the surface. Source scale is coarse (~1:35M). Areas are computed in
EPSG:8857 (Equal Earth).

Stack: GeoPandas, SQLAlchemy, Matplotlib, Shapely, PostgreSQL/PostGIS
Author: Neal A. Doran
"""

import glob
import os

import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from shapely.geometry import LineString

# --------------------------------------------------------------------------- #
# CONFIG - edit these for your environment
# --------------------------------------------------------------------------- #
# Directory holding the nine generalized-geology shapefiles (rx*gen.shp) from
# GSC Open File 5529 (Arcview31/gen).
GEN_DIR = os.path.expanduser("~/data/of_5529/gen")

# Output directory for rendered maps.
OUT_DIR = os.path.expanduser("~/maps")

# Set True to also load the assembled layer into PostGIS. Requires a running
# PostgreSQL/PostGIS database. No password shown here - use a .pgpass file or
# environment credentials rather than hard-coding one.
LOAD_TO_POSTGIS = False
PG_URL = "postgresql+psycopg2://postgres@localhost:5432/column_project"
PG_SCHEMA = "geology"
PG_TABLE = "gsc_world"

COMMON_CRS = "EPSG:4326"      # geographic, for assembling mixed-projection inputs
EQUAL_AREA_CRS = "EPSG:8857"  # Equal Earth, for area computation and rendering

# Peters-style era colors.
PETERS = {
    "Cenozoic": "#F7E017",
    "Mesozoic": "#2E64A8",
    "Paleozoic": "#4CA24B",
    "Precambrian": "#E23A2E",
}
GRAY = "#D9D9D9"
ERAS = ["Cenozoic", "Mesozoic", "Paleozoic", "Precambrian"]


# --------------------------------------------------------------------------- #
# ERA BINNING
# --------------------------------------------------------------------------- #
# The source ERA field uses full ICS era/eon names, including compound spans
# ("Mesozoic-Cenozoic"), sub-Precambrian eras ("Paleoproterozoic"), a bare
# "Phanerozoic", and nulls. We map these down to the four display classes and
# keep everything that does not fit cleanly as an explicit residual class,
# rather than silently forcing it into a color.
_PRECAMBRIAN_TOKENS = (
    "Precambrian", "Proterozoic",
    "Eoarchean", "Paleoarchean", "Mesoarchean", "Neoarchean", "Archean",
    "Paleoproterozoic", "Mesoproterozoic", "Neoproterozoic",
)


def bin_era(value):
    """Map a raw ERA string to a display class."""
    if value is None or str(value).strip() in ("", "None", "(null)"):
        return "excluded_null"
    era = str(value).strip()
    if era in ("Cenozoic", "Mesozoic", "Paleozoic"):
        return era
    # Any purely Precambrian era, or a compound of them.
    if all(tok in _PRECAMBRIAN_TOKENS for tok in era.replace("-", " ").split()):
        return "Precambrian"
    # Compound Phanerozoic spans -> younger era (youngest-at-surface convention).
    if era == "Mesozoic-Cenozoic":
        return "Cenozoic"
    if era == "Paleozoic-Mesozoic":
        return "Mesozoic"
    if era == "Precambrian-Phanerozoic":
        return "spanning_pC_Phan"
    if era == "Phanerozoic":
        return "Phanerozoic_undivided"
    return "other_" + era  # surfaces anything unforeseen instead of hiding it


# --------------------------------------------------------------------------- #
# PIPELINE
# --------------------------------------------------------------------------- #
def load_gen_shapefiles(gen_dir):
    """Read all nine continent shapefiles, reproject to a common CRS, concat."""
    shps = sorted(glob.glob(os.path.join(gen_dir, "rx*gen.shp")))
    if not shps:
        raise FileNotFoundError(f"No rx*gen.shp files found in {gen_dir}")
    parts = []
    for shp in shps:
        gdf = gpd.read_file(shp)
        # Some panels ship in a polar azimuthal projection; blank .prj files are
        # geographic lat/long. Assign then reproject so all inputs align.
        if gdf.crs is None:
            gdf = gdf.set_crs(COMMON_CRS, allow_override=True)
        gdf = gdf.to_crs(COMMON_CRS)
        gdf["src"] = os.path.basename(shp)
        parts.append(gdf[["ERA", "src", "geometry"]])
    world = gpd.GeoDataFrame(
        pd.concat(parts, ignore_index=True), geometry="geometry", crs=COMMON_CRS
    )
    print(f"Assembled {len(world)} polygons from {len(shps)} continent files.")
    return world


def bin_and_measure(world):
    """Add era_class and Equal-Earth area, and print a per-class audit."""
    world = world.copy()
    world["era_class"] = world["ERA"].apply(bin_era)
    world["area_km2"] = world.to_crs(EQUAL_AREA_CRS).geometry.area / 1e6
    audit = (
        world.groupby("era_class")
        .agg(n=("era_class", "size"), area_km2=("area_km2", "sum"))
        .sort_values("area_km2", ascending=False)
    )
    print("\nPer-class polygon count and area:")
    print(audit.to_string())
    return world


def load_to_postgis(world):
    """Optionally load the assembled layer into PostGIS with a GiST index."""
    from sqlalchemy import create_engine, text

    engine = create_engine(PG_URL)
    with engine.begin() as conn:
        conn.execute(text(f"CREATE SCHEMA IF NOT EXISTS {PG_SCHEMA}"))
    world.to_postgis(PG_TABLE, engine, schema=PG_SCHEMA, if_exists="replace",
                     index=False)
    with engine.begin() as conn:
        conn.execute(text(
            f"CREATE INDEX IF NOT EXISTS {PG_TABLE}_gix "
            f"ON {PG_SCHEMA}.{PG_TABLE} USING GIST (geometry)"
        ))
    print(f"\nLoaded {len(world)} rows to {PG_SCHEMA}.{PG_TABLE}.")


# --------------------------------------------------------------------------- #
# RENDERING
# --------------------------------------------------------------------------- #
def _graticule(step=30):
    lines = []
    for lon in range(-180, 181, step):
        lines.append(LineString([(lon, lat) for lat in np.arange(-90, 90.1, 2)]))
    for lat in range(-90, 91, step):
        lines.append(LineString([(lon, lat) for lon in np.arange(-180, 180.1, 2)]))
    return gpd.GeoDataFrame(geometry=lines, crs=COMMON_CRS).to_crs(EQUAL_AREA_CRS)


def render_maps(world, out_dir):
    """Render one all-era map plus four single-era spotlight maps."""
    os.makedirs(out_dir, exist_ok=True)
    world_ea = world.to_crs(EQUAL_AREA_CRS)
    grat = _graticule(30)

    def make_map(mode):
        if mode == "all":
            colors = world_ea["era_class"].map(PETERS).fillna(GRAY)
            handles = [Patch(facecolor=PETERS[e], label=e) for e in ERAS]
            handles.append(Patch(facecolor=GRAY, label="undivided / spanning"))
        else:
            colors = world_ea["era_class"].apply(
                lambda c: PETERS[mode] if c == mode else GRAY
            )
            handles = [Patch(facecolor=PETERS[mode], label=mode),
                       Patch(facecolor=GRAY, label="other")]
        fig, ax = plt.subplots(figsize=(16, 8))
        grat.plot(ax=ax, color="#CCCCCC", linewidth=0.3, zorder=1)
        world_ea.plot(ax=ax, color=colors, edgecolor="white", linewidth=0.08,
                      zorder=2)
        ax.legend(handles=handles, loc="lower left", frameon=False, fontsize=12)
        ax.set_axis_off()
        ax.set_aspect("equal")
        fig.savefig(os.path.join(out_dir, f"gsc_world_{mode}.pdf"),
                    bbox_inches="tight")
        fig.savefig(os.path.join(out_dir, f"gsc_world_{mode}.png"), dpi=300,
                    bbox_inches="tight")
        plt.close(fig)
        print(f"  wrote gsc_world_{mode}")

    for mode in ["all"] + ERAS:
        make_map(mode)
    print(f"\nSaved 5 maps (PDF + PNG) to {out_dir}")


# --------------------------------------------------------------------------- #
def main():
    world = load_gen_shapefiles(GEN_DIR)
    world = bin_and_measure(world)
    if LOAD_TO_POSTGIS:
        load_to_postgis(world)
    render_maps(world, OUT_DIR)


if __name__ == "__main__":
    main()
