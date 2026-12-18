# Carried Off or Covered Up? Wave and sea-level forcing of Caribbean beach seasonality

Code, pre-registered analysis rules and results for:

> Matherson, K. (in preparation). *Carried Off or Covered Up? An Investigation and Classification of the Wave and Sea-Level Forcing of Caribbean Beach Seasonality Using Satellite Imagery.*

The study measures the seasonal shoreline cycle at 243 sandy beaches across the Caribbean from Sentinel-2, Landsat 8/9 and Sentinel-1 imagery (2013–2025). It then asks, beach by beach, whether the cycle follows the seasonal wave climate (ERA5) or seasonal sea level (DUACS altimetry). No field data and no numerical models are used. Everything runs in Google Colab and Google Earth Engine from open data.

## Contents

```
code/cs_common.py        shared functions; every notebook imports it (version 0.8.0)
notebooks/               the analysis, 15 Colab notebooks (run order below)
preregistration/         analysis rules recorded before each analysis was run, with dated
                         amendments, deviations and results appended
results/data_sets/       Data Sets S1–S4 of the paper
results/tables/          every table produced by the notebooks, with captions in table_log.csv
results/figures/         every figure under its manuscript number (PNG 300 dpi + PDF);
                         manifest.csv maps each to the notebook output it came from
scripts/                 code for Figures 1, 11 and 14, which were drawn outside the notebooks
tests/                   synthetic tests of the core functions
```

## Results and data sets

| File | Contents |
|---|---|
| `results/data_sets/DataSetS1_strict_seasonal_fits.csv` | Strict (glint-free) seasonal fit at every study beach (Table 4; 243 rows) |
| `results/data_sets/DataSetS2_glint_aware_seasonal_fits.csv` | Glint-aware seasonal fit at every beach, with tier G flags (Table 5; 243 rows) |
| `results/data_sets/DataSetS3_forcing_seasonality.csv` | Seasonal forcing at every beach: peak month and amplitude of wave power, wave height, wind and sea level (Table S17; 241 rows) |
| `results/data_sets/DataSetS4_forcing_classes.csv` | Beach-by-beach wave and sea-level regression coefficients and H5 classes (Table S18; 241 rows) |

Each beach has an ID of the form `REGION_NNNN` (for example `JAM_0009`) with its latitude, longitude and corrected region in every table. Two beaches (HIS_0015, VEN_0115) have no ERA5 wave data and are absent from S3 and S4.

The per-image shoreline positions, tide series and forcing time series are produced by the notebooks on the user's Google Drive and are not included here because of their size; rerunning the notebooks regenerates them.

## Pre-registration

The three files in `preregistration/` record the rules for the glint-aware fit (notebook 05b), the attribution hypotheses H1–H5 (notebook 07) and the wave setup check (notebook 07b). Each was written before the analysis it governs was run. Later additions (amendments, deviations, results and post-hoc checks) are appended below the rules with their dates. They are exported unedited from the project's working record, so internal file references (`claude/…`) point to their original names; the mapping is `carib_seasonal_05b_rules.md` → `01_glint_aware_fit_rules.md`, `carib_seasonal_attribution_hypotheses.md` → `02_attribution_hypotheses.md`, `carib_seasonal_setup_check_rules.md` → `03_setup_check_rules.md`.

## Reproducing the analysis

### Accounts (all free for research)

- **Google account** with Google Drive and Colab.
- **Google Earth Engine**, registered for noncommercial use, with a Cloud project. Enter the project ID in notebook 01, step 1 (`GEE_PROJECT`); it is saved to the project's `config.json` for the other notebooks. No project ID is stored in this repository.
- **AVISO+**, for the FES2022 tide model (`fes2022b/ocean_tide_extrapolated`). Put the files in `My Drive/CARIB_SEASONAL/tide_models/fes2022b/ocean_tide_extrapolated/`.
- **Copernicus Climate Data Store** (ERA5) and **Copernicus Marine** (DUACS sea level), for notebook 06. Accept the ERA5 licence once on its dataset page.

Credentials are read only from **Colab secrets**: `CDSAPI_KEY`, `COPERNICUSMARINE_USERNAME` and `COPERNICUSMARINE_PASSWORD`. Never paste keys into a notebook.

### Setup

1. Create `My Drive/CARIB_SEASONAL/` and copy the `code/` folder into it, so the module is at `My Drive/CARIB_SEASONAL/code/cs_common.py`.
2. Open each notebook from Drive in Google Colab (a CPU runtime is enough) and run its cells in order. Every notebook mounts Drive, installs what it needs and saves its outputs under `CARIB_SEASONAL/` (`figures/`, `tables/`, `sites/`, `positions/` and so on). All steps can be rerun; long steps are resumable.

### Run order

| Step | Notebook | Setting | What it does |
|---|---|---|---|
| 1 | `01_sites` | — | Candidate sandy beaches from OpenStreetMap, transects every 100 m, reef setting (Allen Coral Atlas), stratified selection of 250 beaches |
| 2 | `02_shorelines` | `RUN_SET="pilot"` | Earth Engine MNDWI profiles and sub-pixel Otsu shorelines at three Jamaican pilot beaches |
| 3 | `03_corrections_qc` | pilot | Quality control, FES2022 tide correction without Sa/Ssa, beach slopes, pilot go/no-go |
| 4 | `02b_method_check` | pilot | Five detection methods compared; blinded visual check |
| 5 | `02c_multisensor_check` | pilot | Landsat 8/9 and Sentinel-1 to fill the summer glint season |
| 6 | `04_full_shorelines`, then `05_full_seasonal` | `RUN_SET="extended_pilot"` | Ten pilot beaches across the region; decision gate for the full run |
| 7 | `02d_seasonal_visual_check` | extended pilot | Blind check of whether shoreline error changes with the season |
| 8 | `04_full_shorelines` | `RUN_SET="selected"` | Shorelines from all three sensors at every study beach |
| 9 | `05_full_seasonal` | selected | Tides, slopes, glint and storm screening, strict multi-sensor seasonal fits (Table 4) |
| 10 | `02e_bright_water` | all sites | Fate of every summer acquisition; causes of bright water; are rejected images wrong? |
| 11 | `05b_glint_aware` | all sites | Glint-aware seasonal fit and validation V1–V3 (Table 5); rules in `preregistration/01_…` |
| 12 | `06_forcing` | all sites | ERA5 waves and wind, DUACS sea level (Table S17) |
| 13 | `07_attribution` | all sites | H1–H5, detection limit, sensitivity tests S1–S2, post-hoc checks; rules in `preregistration/02_…` |
| 14 | `07b_setup_check` | all sites | Wave setup and runup check S3 (Table S21); rules in `preregistration/03_…` |
| 15 | `08_paper_figures` | two beaches | Detection and seasonal cycles at a wave-dominated (LAS_0077) and a sea-level-dominated (CUB_0073) beach |
| 16 | `09_final_figures` | — | Final versions of the figures, numbered as in the manuscript |

Notebooks 02 and 03 (Sentinel-2 only) are the record of the pilot; the full run uses 04 and 05.

Earth Engine and Copernicus products are revised from time to time, and cloud and image availability change as archives are reprocessed. A rerun should reproduce the results closely but not to the last digit.

### Figures drawn outside the notebooks

Figures 1, 11 and 14 were drawn from the result tables with the scripts in `scripts/`. From the repository root:

```
pip install -r requirements.txt
python scripts/fig_mechanisms.py      # Figure 1
python scripts/fig_forcing_maps.py    # Figure 11
python scripts/fig_which_beaches.py   # Figure 14
```

### Tests

From the repository root (needs the packages in `requirements.txt`):

```
python tests/test_core.py
python tests/test_groups.py
python tests/test_methods.py
```

They build synthetic shorelines with a known seasonal cycle, tidal aliasing and glint, and check that the functions recover them.

## Method in brief

- **Imagery:** Sentinel-2 top-of-atmosphere reflectance screened with Cloud Score+; Landsat 8/9 Collection 2 TOA at 30 m; Sentinel-1 VV backscatter where it passes a tracking test.
- **Shorelines:** MNDWI sampled every 10 m along 400 m shore-normal transects; per-image Otsu threshold; sub-pixel crossing.
- **Tides:** FES2022 without the Sa and Ssa constituents, so the seasonal sea-level cycle stays in the data as the signal under test.
- **Beach slopes:** from the record itself, after Vos et al. (2020), with the annual and semi-annual bands excluded.
- **Storms:** images from 1 day before to 45 days after any IBTrACS storm of at least 34 kt within 300 km are removed; everything after Hurricane Melissa (20 October 2025) is excluded.
- **Seasonal fit:** trend plus annual and semi-annual harmonics with one offset per sensor; moving-block bootstrap for intervals.
- **Sun glint:** a pooled linear correction on open-water SWIR-1 brightness, validated by three pre-set tests.
- **Forcing:** shore-normal wave power 0.49·Hs²·T·max(cos(θ − θn), 0) from ERA5; monthly DUACS sea-level anomaly.

## Licence

- **Code** (`code/`, `notebooks/`, `scripts/`, `tests/`): MIT licence; see `LICENSE`.
- **Results, figures and documents** (`results/`, `preregistration/`, this README): Creative Commons Attribution 4.0 International (CC BY 4.0); see `LICENSE-DATA.md`.

The analysis uses third-party data under their own terms, which are not changed by these licences: Copernicus Sentinel data (contains modified Copernicus Sentinel data 2016–2025), Landsat (USGS), ERA5 (Copernicus Climate Change Service), DUACS sea level (Copernicus Marine Service), FES2022 (AVISO/CNES), IBTrACS (NOAA NCEI), OpenStreetMap (© OpenStreetMap contributors, ODbL) and the Allen Coral Atlas.

## Citation

If you use this material, please cite the paper and this archive; see `CITATION.cff`.

## Contact

Kenardo Matherson, independent researcher, Kingston, Jamaica (kenardomatherson1@gmail.com).
