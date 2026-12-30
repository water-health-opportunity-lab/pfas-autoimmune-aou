

import sys
import numpy as np
import pandas as pd
import geopandas as gpd

zcta_path = sys.argv[1]
state_path = sys.argv[2]
lookup_path = sys.argv[3]
overlap_path = sys.argv[4]

#import full-resolution Census boundaries

print("Importing Census boundary resources...", flush=True)

zcta = gpd.read_file(
    zcta_path,
    columns=["ZCTA5CE20", "ALAND20"]
)

states = gpd.read_file(
    state_path,
    columns=["STATEFP", "REGION"]
)

assert len(zcta) == 33791
assert len(states) == 56

assert zcta["ZCTA5CE20"].is_unique
assert zcta["ALAND20"].notna().all()
assert (zcta["ALAND20"] >= 0).all()

# Define ZIP3 identifiers

zcta["zip3"] = (
    zcta["ZCTA5CE20"]
    .astype(str)
    .str.zfill(5)
    .str[:3]
)

#define standard Census region classifications

region_lookup = {
    "1": "Northeast",
    "2": "Midwest",
    "3": "South",
    "4": "West",
    "9": "Outside standard Census regions"
}

states["geographic_census_region"] = (
    states["REGION"]
    .astype(str)
    .map(region_lookup)
)

assert states["geographic_census_region"].notna().all()

assert states["geographic_census_region"].nunique() == 5

#project geographic boundaries into an equal-area CRS

print("Projecting geographic boundaries...", flush=True)

equal_area_crs = "EPSG:6933"

zcta = zcta.to_crs(equal_area_crs)
states = states.to_crs(equal_area_crs)

zcta["geometry"] = zcta.geometry.make_valid()
states["geometry"] = states.geometry.make_valid()

#dissolve state boundaries into geographic regions

regions = (
    states[
        ["geographic_census_region", "geometry"]
    ]
    .dissolve(
        by="geographic_census_region",
        as_index=False
    )
)

assert len(regions) == 5
assert regions.geometry.is_valid.all()

#calculate ZCTA5 geographic region intersections

print("Calculating geographic intersections...", flush=True)

intersections = gpd.overlay(
    zcta[
        [
            "ZCTA5CE20",
            "zip3",
            "ALAND20",
            "geometry"
        ]
    ],
    regions,
    how="intersection",
    keep_geom_type=True,
    make_valid=True
)

intersections["intersection_area_m2"] = (
    intersections.geometry.area
)

intersections = intersections.loc[
    intersections["intersection_area_m2"] > 0
].copy()

#aggregate intersection areas within ZCTA5-region pairs

zcta_region = (
    intersections
    .groupby(
        [
            "ZCTA5CE20",
            "zip3",
            "geographic_census_region"
        ],
        as_index=False
    )
    .agg(
        intersection_area_m2=(
            "intersection_area_m2",
            "sum"
        ),
        zcta_land_area_m2=("ALAND20", "first")
    )
)

assert set(zcta_region["ZCTA5CE20"]) == set(
    zcta["ZCTA5CE20"]
)

#calculate regional allocation proportions

zcta_region["total_intersection_area_m2"] = (
    zcta_region
    .groupby("ZCTA5CE20")["intersection_area_m2"]
    .transform("sum")
)

zcta_region["allocation_proportion"] = (
    zcta_region["intersection_area_m2"] /
    zcta_region["total_intersection_area_m2"]
)

allocation_totals = (
    zcta_region
    .groupby("ZCTA5CE20")["allocation_proportion"]
    .sum()
)

assert np.allclose(
    allocation_totals.to_numpy(),
    1.0
)

#allocate Census-reported ZCTA5 land area

zcta_region["allocated_land_area_m2"] = (
    zcta_region["zcta_land_area_m2"] *
    zcta_region["allocation_proportion"]
)

#aggregate estimated land area to ZIP3-region pairs

print("Aggregating regional land areas to ZIP3...", flush=True)

zip3_region = (
    zcta_region
    .groupby(
        ["zip3", "geographic_census_region"],
        as_index=False
    )
    .agg(
        allocated_land_area_m2=(
            "allocated_land_area_m2",
            "sum"
        )
    )
)

zip3_region = zip3_region.loc[
    zip3_region["allocated_land_area_m2"] > 0
].copy()

zip3_region["total_zip3_land_area_m2"] = (
    zip3_region
    .groupby("zip3")["allocated_land_area_m2"]
    .transform("sum")
)

zip3_region["land_area_proportion"] = (
    zip3_region["allocated_land_area_m2"] /
    zip3_region["total_zip3_land_area_m2"]
)

#count geographic regions intersecting each ZIP3

zip3_region["n_geographic_regions"] = (
    zip3_region
    .groupby("zip3")["geographic_census_region"]
    .transform("nunique")
)

#validate land area preservation

assert np.isclose(
    zip3_region["allocated_land_area_m2"].sum(),
    zcta["ALAND20"].sum(),
    rtol=1e-10
)

zip3_proportion_totals = (
    zip3_region
    .groupby("zip3")["land_area_proportion"]
    .sum()
)

assert np.allclose(
    zip3_proportion_totals.to_numpy(),
    1.0
)

#assign ZIP3 to region with largest estimated land area

zip3_region = zip3_region.sort_values(
    [
        "zip3",
        "allocated_land_area_m2",
        "geographic_census_region"
    ],
    ascending=[True, False, True]
)

zip3_lookup = (
    zip3_region
    .drop_duplicates("zip3", keep="first")
    .rename(
        columns={
            "land_area_proportion":
                "dominant_region_land_proportion"
        }
    )
    .copy()
)

#ID tied maximum regional land areas

maximum_areas = (
    zip3_region
    .groupby("zip3")["allocated_land_area_m2"]
    .transform("max")
)

maximum_ties = (
    zip3_region
    .assign(
        is_maximum=np.isclose(
            zip3_region["allocated_land_area_m2"],
            maximum_areas,
            rtol=1e-10,
            atol=0
        )
    )
    .groupby("zip3")["is_maximum"]
    .sum()
)

zip3_lookup["tied_maximum"] = (
    zip3_lookup["zip3"]
    .map(maximum_ties)
    .gt(1)
)

#validate final geographic classification

assert len(zip3_lookup) == 896
assert zip3_lookup["zip3"].is_unique

assert set(zip3_lookup["zip3"]) == set(
    zcta["zip3"]
)

assert not zip3_lookup["tied_maximum"].any()

assert (
    zip3_lookup["dominant_region_land_proportion"]
    .between(0, 1)
    .all()
)

#save public geographic classification resources

zip3_lookup.to_csv(
    lookup_path,
    index=False
)

zip3_region.to_csv(
    overlap_path,
    index=False
)

#print aggregate geographic processing results

print("Geographic classification completed.", flush=True)

print(
    "Public ZIP3 areas:",
    len(zip3_lookup)
)

print(
    "ZIP3 areas intersecting multiple geographic regions:",
    int(
        (zip3_lookup["n_geographic_regions"] > 1)
        .sum()
    )
)

print(
    "Minimum dominant-region land proportion:",
    round(
        zip3_lookup[
            "dominant_region_land_proportion"
        ].min(),
        6
    )
)

print(
    "Tied maximum regional land areas:",
    int(zip3_lookup["tied_maximum"].sum())
)

print(
    zip3_lookup
    .groupby("geographic_census_region")
    .size()
    .to_string()
)


