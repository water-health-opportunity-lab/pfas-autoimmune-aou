
import sys
import json
from pathlib import Path

import pandas as pd
import geopandas as gpd
import pyogrio

resource_directory = Path(sys.argv[1])
processing_directory = Path(sys.argv[2])

zcta_archive = (
    resource_directory / "tl_2024_us_zcta520.zip"
)

state_archive = (
    resource_directory / "tl_2024_us_state.zip"
)

#inspect source attribute structures

zcta_info = pyogrio.read_info(
    str(zcta_archive)
)

state_info = pyogrio.read_info(
    str(state_archive)
)

attribute_inventory = pd.concat(
    [
        pd.DataFrame({
            "geography": "ZCTA5",
            "attribute": zcta_info["fields"]
        }),
        pd.DataFrame({
            "geography": "State and equivalent",
            "attribute": state_info["fields"]
        })
    ],
    ignore_index=True
)

attribute_inventory.to_csv(
    processing_directory /
    "geographic_attribute_inventory.csv",
    index=False
)

#ID required geographic attributes

zcta_identifier = "ZCTA5CE20"

state_attributes = [
    "STATEFP",
    "STUSPS",
    "NAME"
]

assert zcta_identifier in zcta_info["fields"]

assert all(
    field in state_info["fields"]
    for field in state_attributes
)

#import only required attributes and geometry

zcta = gpd.read_file(
    zcta_archive,
    columns=[zcta_identifier],
    engine="pyogrio"
)

states = gpd.read_file(
    state_archive,
    columns=state_attributes,
    engine="pyogrio"
)

#preserve geographic identifiers

zcta[zcta_identifier] = (
    zcta[zcta_identifier].astype("string")
)

states["STATEFP"] = (
    states["STATEFP"].astype("string")
)

#summarize source geometries

def summarize_geometry(data, geography, identifier):

    return {
        "geography": geography,
        "n_features": len(data),
        "n_unique_identifiers":
            data[identifier].nunique(),
        "n_missing_identifiers":
            int(data[identifier].isna().sum()),
        "n_missing_geometries":
            int(data.geometry.isna().sum()),
        "n_empty_geometries":
            int(data.geometry.is_empty.sum()),
        "n_invalid_geometries":
            int(
                (
                    data.geometry.notna()
                    & ~data.geometry.is_valid
                ).sum()
            ),
        "crs": str(data.crs),
        "geometry_types": ", ".join(
            sorted(
                data.geom_type.dropna().unique()
            )
        )
    }

geometry_inventory = pd.DataFrame(
    [
        summarize_geometry(
            zcta,
            "ZCTA5",
            zcta_identifier
        ),
        summarize_geometry(
            states,
            "State and equivalent",
            "STATEFP"
        )
    ]
)

geometry_inventory.to_csv(
    processing_directory /
    "geographic_geometry_inventory.csv",
    index=False
)

#validate source identifiers and CRS

assert zcta.crs is not None
assert states.crs is not None

assert zcta[zcta_identifier].notna().all()
assert zcta[zcta_identifier].is_unique

assert (
    zcta[zcta_identifier]
    .str.fullmatch(r"[0-9]{5}")
    .all()
)

assert states["STATEFP"].notna().all()
assert states["STATEFP"].is_unique

assert (
    states["STATEFP"]
    .str.fullmatch(r"[0-9]{2}")
    .all()
)

#derive three-digit geographic prefixes

zcta["zip3"] = (
    zcta[zcta_identifier].str[:3]
)

zip3_inventory = (
    zcta.groupby("zip3")
    .size()
    .reset_index(name="n_zcta5")
    .sort_values("zip3")
)

zip3_inventory.to_csv(
    processing_directory /
    "census_zip3_inventory.csv",
    index=False
)

#inventory state and territorial coverage

state_inventory = (
    states[state_attributes]
    .sort_values("STATEFP")
)

state_inventory.to_csv(
    processing_directory /
    "census_state_inventory.csv",
    index=False
)

#summarize geographic identifier structure

identifier_summary = pd.DataFrame([
    {
        "metric": "Unique ZCTA5 identifiers",
        "value": zcta[zcta_identifier].nunique()
    },
    {
        "metric": "Unique ZIP3 prefixes",
        "value": zcta["zip3"].nunique()
    },
    {
        "metric": "State and equivalent identifiers",
        "value": states["STATEFP"].nunique()
    },
    {
        "metric": "Minimum ZCTA5 polygons per ZIP3",
        "value": zip3_inventory["n_zcta5"].min()
    },
    {
        "metric": "Median ZCTA5 polygons per ZIP3",
        "value": zip3_inventory["n_zcta5"].median()
    },
    {
        "metric": "Maximum ZCTA5 polygons per ZIP3",
        "value": zip3_inventory["n_zcta5"].max()
    }
])

identifier_summary.to_csv(
    processing_directory /
    "geographic_identifier_summary.csv",
    index=False
)

print("Geographic boundary import completed.")
print(geometry_inventory.to_string(index=False))
print(identifier_summary.to_string(index=False))

