# Reconstructing the PFAS-autoimmune disease analysis

## Workspace

Create an authorized All of Us Workbench workspace using the original
CDR release and access tier. Reestablish the data resources referenced
in the original cohort and covariate preparation notebooks.

Clone this repository and select backup/workbench-2026-12-30.

Recreate the shared analytical directory:

/home/rstudio/workspace/pfas_aid_shared

Keep this backup intact as the reference copy. Restore the required
source files and public inputs to the new analytical directory,
preserving their relative paths.

## Software

Reinstall the required packages using the inventories in reproducibility/.

The spatial Python environment was located at:

/home/rstudio/.venvs/pfas_spatial

Create the virtual environment outside the workspace mount.

## Environmental inputs

Current exploratory analysis:
Exploratory paper/UCMR5_ZIP3_primary.csv

Earlier X01 application:
environmental_data/ucmr5_zip3_contaminant.csv

## Public geographic inputs

Restore these archives into Exploratory paper/spatial_resources/:

https://www2.census.gov/geo/tiger/TIGER2024/STATE/tl_2024_us_state.zip

https://www2.census.gov/geo/tiger/TIGER2024/ZCTA520/tl_2024_us_zcta520.zip

Regenerate derived geographic resources using the preserved spatial scripts.

## Notebook reconstruction sequence

Review the dependencies of each notebook before running.

- DataSetup_CovariateConstruction.Rmd
- PFAS_AID_Descriptive_Analysis.Rmd
- PFAS_AID_01_Statistical_Preparation.Rmd
- PFAS_AID_02_Gibbs_Sampler_Development.Rmd
- PFAS_AID_03_Prior_Predictive_Calibration.Rmd

Run code/cohort_construction.Rmd if its outputs are required.

The archived statistical analysis notebook is retained for reference,
not as the current estimation pathway.

Regenerate protected analytical objects and required sampling
checkpoints inside the authorized Workbench.

Regenerate manifests for newly created analytical artifacts. Do not
bypass checksum verification or simply reuse stale artifact manifests.

## Recorded development status

Statistical preparation: version 2.0.0
Scientific model: version 2.0.0
Gibbs sampler: version 1.0.0
U1 architecture: G3_S2_I
U2 architecture: G3_S2
Polya-Gamma generator: pgdraw

Prior predictive numerical validation: 82/82 passed.
Pilot computational reproducibility: 6/6 passed.

Final batch size, simulation size, and numerical prior remain pending.
Revised disease-specific posterior estimation has not been performed.

Compare reconstructed results against the preserved validation records.

A clean reconstruction in a new Workbench has not yet been tested.
