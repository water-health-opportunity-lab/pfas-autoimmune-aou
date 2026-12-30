
import sys
import time
import gzip
import csv
from pathlib import Path

import pandas as pd
import geopandas as gpd
import numpy as np

from pyproj import CRS

processing_directory = Path(sys.argv[1])

start_time = time.perf_counter()

#import full-resolution geographic boundaries

zip3 = gpd.read_file(
    processing_directory /
    "census_zip3_2024_full.gpkg",
    layer="zip3",
    engine="pyogrio"
)

states = gpd.read_file(
    processing_directory /
    "census_states_2024_full.gpkg",
    layer="states",
    engine="pyogrio"
)

zip3["zip3"] = zip3["zip3"].astype("string")

#define cartographic regions

state_region_lookup = {
    "AK": "Alaska",
    "HI": "Hawaii",
    "PR": "Caribbean",
    "VI": "Caribbean",
    "AS": "American Samoa",
    "GU": "Guam",
    "MP": "Northern Mariana Islands"
}

states["map_region"] = (
    states["STUSPS"]
    .map(state_region_lookup)
    .fillna("Contiguous United States")
)

#define locally centered equal-area projections

def local_equal_area(latitude, longitude):

    return CRS.from_proj4(
        f"+proj=laea "
        f"+lat_0={latitude} "
        f"+lon_0={longitude} "
        f"+datum=WGS84 "
        f"+units=m +no_defs"
    )

region_specifications = {
    "Contiguous United States": {
        "crs": CRS.from_epsg(5070),
        "tolerance": 500
    },
    "Alaska": {
        "crs": CRS.from_epsg(3338),
        "tolerance": 500
    },
    "Hawaii": {
        "crs": local_equal_area(20.5, -157),
        "tolerance": 100
    },
    "Caribbean": {
        "crs": local_equal_area(18.2, -65.5),
        "tolerance": 100
    },
    "American Samoa": {
        "crs": local_equal_area(-14.3, -170.5),
        "tolerance": 50
    },
    "Guam": {
        "crs": local_equal_area(13.4, 144.8),
        "tolerance": 50
    },
    "Northern Mariana Islands": {
        "crs": local_equal_area(16, 145.5),
        "tolerance": 50
    }
}

#separate disconnected ZIP3 polygon components

zip3_components = (
    zip3[["zip3", "geometry"]]
    .explode(index_parts=False)
    .reset_index(drop=True)
)

zip3_components["component_id"] = np.arange(
    1,
    len(zip3_components) + 1
)

assert zip3_components.geom_type.eq("Polygon").all()

#assign components to cartographic regions using interior representative points

representative_points = gpd.GeoDataFrame(
    zip3_components[["component_id"]].copy(),
    geometry=zip3_components.geometry.representative_point(),
    crs=zip3_components.crs
)

component_region_matches = gpd.sjoin(
    representative_points,
    states[["map_region", "geometry"]],
    how="left",
    predicate="within"
)

component_region_lookup = (
    component_region_matches[
        ["component_id", "map_region"]
    ]
    .drop_duplicates()
)

#stop rather than silently assign unmatched or geographically ambiguous polygon components

assert component_region_lookup[
    "map_region"
].notna().all(), "Unmatched polygon components."

assert component_region_lookup[
    "component_id"
].is_unique, "Ambiguous cartographic region assignments."

zip3_components = zip3_components.merge(
    component_region_lookup,
    on="component_id",
    how="left",
    validate="one_to_one"
)

assert zip3_components["map_region"].notna().all()

#separate disconnected state polygon components

state_components = (
    states[
        ["STATEFP", "STUSPS", "map_region", "geometry"]
    ]
    .explode(index_parts=False)
    .reset_index(drop=True)
)

state_components["component_id"] = np.arange(
    1,
    len(state_components) + 1
)

#transform and simplify each cartographic region

def prepare_region(data, region):

    specification = region_specifications[region]

    projected = data.to_crs(
        specification["crs"]
    ).copy()

    assert projected.geometry.is_valid.all(), (
        f"Invalid projected geometry: {region}"
    )

    simplified = projected.copy()

    simplified["geometry"] = (
        projected.geometry.simplify(
            tolerance=specification["tolerance"],
            preserve_topology=True
        )
    )

    assert simplified.geometry.notna().all()
    assert (~simplified.geometry.is_empty).all()
    assert simplified.geometry.is_valid.all()
    assert simplified.geom_type.eq("Polygon").all()

    return projected, simplified

#extract exterior and interior ring coordinates

def write_polygon_coordinates(
    writer,
    data,
    identifier_column,
    region
):

    n_vertices = 0

    for _, row in data.iterrows():

        polygon = row.geometry

        polygon_id = (
            f"{row[identifier_column]}_"
            f"{row['component_id']}"
        )

        rings = [
            ("exterior", polygon.exterior)
        ]

        rings.extend(
            ("interior", ring)
            for ring in polygon.interiors
        )

        for ring_index, (ring_type, ring) in enumerate(
            rings,
            start=1
        ):

            ring_id = (
                f"{polygon_id}_{ring_index}"
            )

            for vertex_order, coordinate in enumerate(
                ring.coords,
                start=1
            ):

                x, y = coordinate[:2]

                assert np.isfinite(x)
                assert np.isfinite(y)

                writer.writerow([
                    row[identifier_column],
                    region,
                    polygon_id,
                    ring_id,
                    ring_type,
                    vertex_order,
                    round(x, 3),
                    round(y, 3)
                ])

                n_vertices += 1

    return n_vertices

#create compressed visualization coordinate files

zip3_coordinate_path = (
    processing_directory /
    "zip3_cartographic_coordinates.csv.gz"
)

state_coordinate_path = (
    processing_directory /
    "state_cartographic_coordinates.csv.gz"
)

cartographic_summary = []

with gzip.open(
    zip3_coordinate_path,
    "wt",
    newline=""
) as zip3_file, gzip.open(
    state_coordinate_path,
    "wt",
    newline=""
) as state_file:

    zip3_writer = csv.writer(zip3_file)
    state_writer = csv.writer(state_file)

    coordinate_columns = [
        "map_region",
        "polygon_id",
        "ring_id",
        "ring_type",
        "vertex_order",
        "x",
        "y"
    ]

    zip3_writer.writerow(
        ["zip3"] + coordinate_columns
    )

    state_writer.writerow(
        ["STATEFP"] + coordinate_columns
    )

    for region, specification in (
        region_specifications.items()
    ):

        print(
            f"Preparing {region}...",
            flush=True
        )

        regional_zip3 = zip3_components.loc[
            zip3_components["map_region"] == region
        ].copy()

        regional_states = state_components.loc[
            state_components["map_region"] == region
        ].copy()

        n_zip3_vertices = 0
        n_state_vertices = 0

        if not regional_zip3.empty:

            zip3_projected, zip3_simplified = (
                prepare_region(
                    regional_zip3,
                    region
                )
            )

            n_zip3_vertices = (
                write_polygon_coordinates(
                    zip3_writer,
                    zip3_simplified,
                    "zip3",
                    region
                )
            )

        if not regional_states.empty:

            state_projected, state_simplified = (
                prepare_region(
                    regional_states,
                    region
                )
            )

            n_state_vertices = (
                write_polygon_coordinates(
                    state_writer,
                    state_simplified,
                    "STATEFP",
                    region
                )
            )

        cartographic_summary.append({
            "map_region": region,
            "n_zip3": regional_zip3["zip3"].nunique(),
            "n_zip3_components": len(regional_zip3),
            "n_state_equivalents":
                regional_states["STATEFP"].nunique(),
            "simplification_tolerance_m":
                specification["tolerance"],
            "n_zip3_vertices": n_zip3_vertices,
            "n_state_vertices": n_state_vertices
        })

#validate preservation of geographic identifiers

assert set(zip3_components["zip3"]) == set(
    zip3["zip3"]
)

assert set(state_components["STATEFP"]) == set(
    states["STATEFP"]
)

#save public cartographic region membership

(
    zip3_components[["zip3", "map_region"]]
    .drop_duplicates()
    .sort_values(["zip3", "map_region"])
    .to_csv(
        processing_directory /
        "zip3_cartographic_region_lookup.csv",
        index=False
    )
)

cartographic_summary = pd.DataFrame(
    cartographic_summary
)

cartographic_summary.to_csv(
    processing_directory /
    "cartographic_processing_summary.csv",
    index=False
)

elapsed_minutes = (
    time.perf_counter() - start_time
) / 60

print("Cartographic processing completed.")
print(cartographic_summary.to_string(index=False))
print(
    f"Elapsed processing time: "
    f"{elapsed_minutes:.2f} minutes"
)

