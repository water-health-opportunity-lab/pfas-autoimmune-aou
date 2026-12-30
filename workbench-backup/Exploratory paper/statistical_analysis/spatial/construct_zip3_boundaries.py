
import sys
import time
from pathlib import Path

import pandas as pd
import geopandas as gpd

resource_directory = Path(sys.argv[1])
processing_directory = Path(sys.argv[2])

start_time = time.perf_counter()

#define source geographic resources

zcta_archive = (
    resource_directory / "tl_2024_us_zcta520.zip"
)

state_archive = (
    resource_directory / "tl_2024_us_state.zip"
)

#import required source attributes and geometry

zcta = gpd.read_file(
    zcta_archive,
    columns=["ZCTA5CE20"],
    engine="pyogrio"
)

states = gpd.read_file(
    state_archive,
    columns=["STATEFP", "STUSPS", "NAME"],
    engine="pyogrio"
)

#construct three-digit geographic identifiers

zcta["ZCTA5CE20"] = (
    zcta["ZCTA5CE20"].astype("string")
)

zcta["zip3"] = (
    zcta["ZCTA5CE20"].str[:3]
)

assert zcta["zip3"].notna().all()

assert (
    zcta["zip3"]
    .str.fullmatch(r"[0-9]{3}")
    .all()
)

assert zcta.geometry.is_valid.all()
assert states.geometry.is_valid.all()

#count constituent ZCTA5 polygons

zcta_counts = (
    zcta.groupby("zip3")
    .size()
    .reset_index(name="n_zcta5")
)

#dissolve ZCTA5 polygons by ZIP3 prefix

print(
    "Constructing ZIP3 polygons...",
    flush=True
)

zip3 = (
    zcta[["zip3", "geometry"]]
    .dissolve(
        by="zip3",
        as_index=False,
        method="unary"
    )
)

zip3 = zip3.merge(
    zcta_counts,
    on="zip3",
    how="left",
    validate="one_to_one"
)

zip3 = (
    zip3[["zip3", "n_zcta5", "geometry"]]
    .sort_values("zip3")
    .reset_index(drop=True)
)

#preserve state identifiers

states["STATEFP"] = (
    states["STATEFP"].astype("string")
)

states = (
    states.sort_values("STATEFP")
    .reset_index(drop=True)
)

#validate dissolved geometries

polygon_types = [
    "Polygon",
    "MultiPolygon"
]

validation = {
    "All source ZIP3 prefixes retained":
        set(zip3["zip3"]) == set(zcta["zip3"]),

    "ZIP3 identifiers complete":
        bool(zip3["zip3"].notna().all()),

    "ZIP3 identifiers unique":
        bool(zip3["zip3"].is_unique),

    "ZIP3 identifiers contain three digits":
        bool(
            zip3["zip3"]
            .str.fullmatch(r"[0-9]{3}")
            .all()
        ),

    "All constituent ZCTA5 polygons accounted for":
        int(zip3["n_zcta5"].sum()) == len(zcta),

    "No missing ZIP3 geometries":
        bool(zip3.geometry.notna().all()),

    "No empty ZIP3 geometries":
        bool((~zip3.geometry.is_empty).all()),

    "All ZIP3 geometries valid":
        bool(zip3.geometry.is_valid.all()),

    "All ZIP3 geometries polygonal":
        bool(
            zip3.geom_type.isin(polygon_types).all()
        ),

    "Original coordinate reference system retained":
        zip3.crs == zcta.crs,

    "All state geometries retained":
        len(states) == 56
}

validation_table = pd.DataFrame({
    "validation": list(validation.keys()),
    "passed": list(validation.values())
})

validation_table.to_csv(
    processing_directory /
    "zip3_polygon_construction_validation.csv",
    index=False
)

assert all(validation.values()), (
    validation_table.to_string(index=False)
)

#save full-resolution public geographic resources

zip3_output = (
    processing_directory /
    "census_zip3_2024_full.gpkg"
)

state_output = (
    processing_directory /
    "census_states_2024_full.gpkg"
)

#replace previously generated spatial outputs

for output in [zip3_output, state_output]:
    if output.exists():
        output.unlink()

zip3.to_file(
    zip3_output,
    layer="zip3",
    driver="GPKG",
    engine="pyogrio",
    index=False
)

states.to_file(
    state_output,
    layer="states",
    driver="GPKG",
    engine="pyogrio",
    index=False
)

#summarize constructed geographic boundaries

geometry_summary = pd.DataFrame([
    {
        "geography": "ZIP3",
        "n_features": len(zip3),
        "n_polygon":
            int((zip3.geom_type == "Polygon").sum()),
        "n_multipolygon":
            int((zip3.geom_type == "MultiPolygon").sum()),
        "n_invalid":
            int((~zip3.geometry.is_valid).sum()),
        "crs": str(zip3.crs),
        "size_mb":
            zip3_output.stat().st_size / 1024**2
    },
    {
        "geography": "State and equivalent",
        "n_features": len(states),
        "n_polygon":
            int((states.geom_type == "Polygon").sum()),
        "n_multipolygon":
            int((states.geom_type == "MultiPolygon").sum()),
        "n_invalid":
            int((~states.geometry.is_valid).sum()),
        "crs": str(states.crs),
        "size_mb":
            state_output.stat().st_size / 1024**2
    }
])

geometry_summary.to_csv(
    processing_directory /
    "constructed_geographic_geometry_summary.csv",
    index=False
)

#save public ZIP3 identifier inventory

zip3[["zip3", "n_zcta5"]].to_csv(
    processing_directory /
    "constructed_zip3_inventory.csv",
    index=False
)

elapsed_minutes = (
    time.perf_counter() - start_time
) / 60

print("ZIP3 polygon construction completed.")
print(geometry_summary.to_string(index=False))
print(
    f"Elapsed processing time: "
    f"{elapsed_minutes:.2f} minutes"
)

