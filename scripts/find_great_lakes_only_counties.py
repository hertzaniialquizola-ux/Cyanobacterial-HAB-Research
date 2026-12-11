#!/usr/bin/env python3
"""
find_great_lakes_only_counties.py

Step 1 of the "Great Lakes exclusion" sensitivity analysis.

Finds counties whose lake exposure can only come from the near-shore band
(water outside every county polygon, assigned to the nearest county within
5 km of shore, as in build_alt_cei_v2.py). These are the counties to drop in
the sensitivity analysis. It also flags every near-shore county (a stricter
version) so both exclusions can be run.

Run from the project root, in the geospatial environment:

    conda activate hab-geo
    python scripts/find_great_lakes_only_counties.py

Writes:
    outputs/great_lakes_nearshore_counties.csv   (all CONUS counties, with flags)
    outputs/great_lakes_only_fips.csv            (one column, fips: drop list A)
    outputs/great_lakes_all_nearshore_fips.csv   (one column, fips: drop list B)

Rules (edit the constants below to change them):
  * lake = NHDPlus LakePond/Reservoir, area >= 1 km2 (same filter as the panel)
  * a lake has "open water" if more than half of it lies outside the county
    polygons (the Great Lakes, and similar). Only open-water lakes (and parts
    of lakes outside the counties of 5 km2 or more) create near-shore counties.
  * a county is near-shore if it lies within 5 km of that outside water
  * a county "has an inland lake" if lakes that are NOT open water cover at
    least 0.5 km2 inside it
  * Great-Lakes-only = near-shore AND no inland lake (drop list A)
  * all near-shore  = near-shore, whether or not it has an inland lake (list B)
"""
import glob
import os
import sys

import pandas as pd
import geopandas as gpd
from shapely.geometry import box
from shapely.ops import unary_union

# ---- settings -------------------------------------------------------------
COUNTY_SHP = "data/raw/census/county_boundaries/cb_2022_us_county_20m.shp"
LAKE_GLOB = "data/raw/nhdplus/by_state/waterbodies_*.gpkg"
OUT_DIR = "outputs"
CRS = "EPSG:5070"            # CONUS Albers, metres
MIN_LAKE_KM2 = 1.0           # same lake filter as the panel
NEARSHORE_M = 5000           # same band as build_alt_cei_v2.py (NEARSHORE_KM = 5)
OUTSIDE_MIN_KM2 = 5.0        # ignore tiny slivers of water outside county polygons
OPEN_WATER_FRAC = 0.5        # lake is "open water" if > this share lies outside counties
INLAND_MIN_KM2 = 0.5         # county has an inland lake if non-open-water lake area >= this
NON_CONUS_STATEFP = {"02", "15", "60", "66", "69", "72", "78"}
LAKE_TYPES = {"LakePond", "Reservoir"}
# ---------------------------------------------------------------------------


def lower_cols(g):
    geom = g.geometry.name
    g.columns = [c if c == geom else c.lower() for c in g.columns]
    return g


def read_lakes():
    paths = sorted(glob.glob(LAKE_GLOB))
    if not paths:
        sys.exit(f"No files match {LAKE_GLOB}. Run from the project root.")
    parts = []
    for p in paths:
        try:
            g = gpd.read_file(p, where="areasqkm >= 1.0", engine="pyogrio")
        except Exception:
            g = gpd.read_file(p)
        g = lower_cols(g)
        if "ftype" not in g.columns or "areasqkm" not in g.columns:
            print(f"  skipping {p}: no ftype/areasqkm columns ({list(g.columns)[:8]}...)")
            continue
        g = g[g["ftype"].isin(LAKE_TYPES) & (g["areasqkm"] >= MIN_LAKE_KM2)]
        parts.append(g)
    lakes = pd.concat(parts, ignore_index=True)
    lakes = gpd.GeoDataFrame(lakes, geometry=parts[0].geometry.name, crs=parts[0].crs)
    # lakes that cross state lines appear in several by-state files
    for key in ("permanent_identifier", "comid", "reachcode"):
        if key in lakes.columns and lakes[key].notna().any():
            lakes = lakes.drop_duplicates(subset=key)
            break
    else:
        lakes = lakes.drop_duplicates(subset=["areasqkm"])
    lakes = lakes.to_crs(CRS).reset_index(drop=True)
    print(f"Lakes kept: {len(lakes)} (ftype in {sorted(LAKE_TYPES)}, >= {MIN_LAKE_KM2} km2)")
    return lakes


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    counties = lower_cols(gpd.read_file(COUNTY_SHP))
    counties = counties[~counties["statefp"].isin(NON_CONUS_STATEFP)].to_crs(CRS)
    counties = counties.reset_index(drop=True)
    print(f"CONUS counties: {len(counties)}")
    lakes = read_lakes()

    sindex = counties.sindex
    inland_km2 = pd.Series(0.0, index=counties.index)
    near = {}  # county index -> set of lake names that put it in the band
    name_col = "gnis_name" if "gnis_name" in lakes.columns else None

    for n, row in enumerate(lakes.itertuples(index=False)):
        geom = row.geometry
        if geom is None or geom.is_empty:
            continue
        minx, miny, maxx, maxy = geom.bounds
        pad = NEARSHORE_M + 2000
        cand = sindex.query(box(minx - pad, miny - pad, maxx + pad, maxy + pad))
        if len(cand) == 0:
            continue
        sub = counties.iloc[cand]
        union = unary_union(sub.geometry.values)
        outside = geom.difference(union)
        lake_km2 = geom.area / 1e6
        out_km2 = outside.area / 1e6
        open_water = lake_km2 > 0 and (out_km2 / lake_km2) > OPEN_WATER_FRAC
        lake_name = None
        if name_col:
            lake_name = getattr(row, name_col)
        lake_name = lake_name if isinstance(lake_name, str) and lake_name else f"unnamed lake #{n}"

        if out_km2 >= OUTSIDE_MIN_KM2:
            dist = sub.geometry.distance(outside)
            for idx in sub.index[(dist.values <= NEARSHORE_M)]:
                near.setdefault(idx, set()).add(lake_name)
        if not open_water:
            inter_km2 = sub.geometry.intersection(geom).area / 1e6
            for idx, a in inter_km2.items():
                if a > 0:
                    inland_km2[idx] += a
        if (n + 1) % 500 == 0:
            print(f"  processed {n + 1}/{len(lakes)} lakes")

    out = pd.DataFrame({
        "fips": counties["geoid"].astype(str).str.zfill(5),
        "county": counties["name"],
        "state": counties["stusps"] if "stusps" in counties.columns else counties["statefp"],
        "nearshore": [i in near for i in counties.index],
        "inland_lake_km2": inland_km2.round(2).values,
        "nearshore_lakes": ["; ".join(sorted(near.get(i, []))) for i in counties.index],
    })
    out["has_inland_lake"] = out["inland_lake_km2"] >= INLAND_MIN_KM2
    out["gl_only"] = out["nearshore"] & ~out["has_inland_lake"]
    out.to_csv(f"{OUT_DIR}/great_lakes_nearshore_counties.csv", index=False)
    out.loc[out["gl_only"], ["fips"]].to_csv(f"{OUT_DIR}/great_lakes_only_fips.csv", index=False)
    out.loc[out["nearshore"], ["fips"]].to_csv(f"{OUT_DIR}/great_lakes_all_nearshore_fips.csv", index=False)

    print()
    print(f"Near-shore counties (list B):               {int(out['nearshore'].sum())}")
    print(f"Near-shore with no inland lake (list A):    {int(out['gl_only'].sum())}")
    print()
    print("Which water bodies create the near-shore band (counties per lake):")
    counts = {}
    for names in near.values():
        for nm in names:
            counts[nm] = counts.get(nm, 0) + 1
    for nm, c in sorted(counts.items(), key=lambda kv: -kv[1])[:25]:
        print(f"  {c:4d}  {nm}")
    print()
    print("Great-Lakes-only counties (list A):")
    print(out.loc[out["gl_only"], ["fips", "county", "state", "nearshore_lakes"]].to_string(index=False))
    print()
    luc = out[out["fips"] == "39095"]
    print("Sanity check, Lucas County OH (Toledo; the paper says it enters via the Lake Erie band):")
    print(luc.to_string(index=False))
    print("\nDone. Review the lake list above: if it shows water bodies other than the Great Lakes "
          "(for example Lake Champlain or Lake St. Clair), decide whether those counties should be dropped too.")


if __name__ == "__main__":
    main()
