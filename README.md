# NYS GHG: Modeling for upscaling greenhouse gas fluxes from wetlands in New York State

The project focuses on using chamber measurement data from 48 weland sites across NYS to build models that can be applied across new geospatial maps of wetlands built by a deep learning model

## Workflow
For the most part, data used here are either specifically GHG data collected for the project or processed by another project repository repsonsible for executing geospatial data processing (`NYS_Wetlands_Data/`). 

Geospatial data should be extracted using the 48 site locations and appended to dataframes in .csv format

Modeling is done in R scripts or Quarto notebooks (.qmd)

Upscaling (decided 2026-11-28) is by EPA Level III ecoregion: see [CH4 upscaling](#ch4-upscaling) below. Covariate models of the form $GHG \sim DEM + CHM + TWI$, predicted from raster bands in `NYS_Wetlands_Prod`/`NYS_Wetlands_Data`, were tested and are kept only as a possible sensitivity check (`CURRENT_RESULTS.md` §1).

Climate data (ERA5-Land, PRISM normals) are extracted from Google Earth Engine in `Python_Code_Analysis/GHG_Climate_Extraction.ipynb`.

Modeling findings so far are summarized in `CURRENT_RESULTS.md`.


## Current outline

`Data/` Holds all data 

- `Data/GHG/` holds GHG data observations. Right now it's a bit messy but the main data sources should be `NYDEC_GHG_Sites_6347.gpkg` which contains field-collected predictor data but **not** geospatial predictor data. The `Latitude` and `Longitude` locations in `NYDEC_GHG_Sites_6347.gpkg` provide location for these observations that can be used to extract geospatial predictors.
- `NYDEC_GHG_Sites_EcoEPA_6347.gpkg` (2026-11-25) is the site file used by the modeling workflow: GPS-corrected locations, flux observations (96 rows = 48 sites x 2 rounds), and `Ecoregion_EPA`, the EPA Level III ecoregion name. `GHG_Raster_Extraction.R` reads it and writes `NYDEC_GHG_Site_RasterPredictors.csv`, where `Ecoregion` is the EPA name, `US_L3CODE` its code, and `Ecoregion_NYDEC` the original sampling-stratum label (one-to-one with the four sampled EPA ecoregions).
- `Data/Ecoregions/NY_ECO_L3_6347.gpkg` holds the EPA Level III ecoregion polygons for NY (9 ecoregions; 4 sampled). These zone the statewide upscaling.
- Other iterations of ``NYDEC_GHG_Sites_6347*` have geospatial data extracted already, with the modeling dataframe output as `NYDEC_GHG_Model_Data.csv`. However these should be re-processed with new predictor extraction strategies (See TBD)

`R_Code_Analysis/` holds modeling analysis scripts, and currently (11/25/2026) 

- `GHG_Processing.R` – processes, explores, and creates dataframes for modeling
- `GHG_Raster_Extraction.R` – extracts 10/30/50 m window raster predictors at the sites
- `GHG_Raster_EDA.qmd` – predictor collinearity and univariate flux relationships
- `GHG_Dredge.qmd` – all-subsets model selection on site means, with permutation tests and nested CV
- `GHG_Model_SiteRanef.qmd` – visit-level models with a site random effect
- `GHG_Model_SiteMeans.qmd` – ecoregion-only vs. complex CH4 models for upscaling
- `Archive/GHG_Modeling.R` – earlier modeling script

## TBD

- Python notebook using Google Earth Engine to re-extract the climate and weather data from GHG point locations
- R script to extract re-extract raster predictors from `NYS_Wetlands_Data/` and potentially wetland probability from `NYS_Wetlands_Prod` inference maps made by model version `p027`
    - Need to decide how to extract data since 1m resolution pixel extraction does not capture representative conditions in the wetland sample location
    - Idea: extract using a buffer or moving window approach where points are the center pixel and raster predictor metrics are extracted with functions for the surrounding pixels. This would translate to model prediction using a moving window on each wetland pixel from the maps in `NYS_Wetlands_Prod`
- R modeling script needs to decide on model structure and how to capture auto-correlation
    - can explore autocorrelation in `GHG_Processing.R` 





## CH4 upscaling

Decisions made 2026-11-28. Statewide CH4 is estimated by ecoregion as

$$E_{eco} = \bar F_{eco} \times A_{eco} \times H_{eco}, \qquad A_{eco} = \sum_i P_i \cdot 1\,\text{m}^2$$

where $\bar F_{eco}$ is the arithmetic mean hourly flux for the ecoregion, $H_{eco}$ the flux-hours in the season (24 h per day since 2026-12-02; day length only in the night flux = 0 sensitivity), and $A_{eco}$ is the wetland area. Since 2026-12-01 the headline area is the **mapped extent** $A_{eco} = \#\{i : P_i \ge 0.5\} \cdot 1\,\text{m}^2$, with the expected area $\sum P_i$ (shown above) reported alongside with the same statistics. $P_i$ is the calibrated wetland probability of each 1 m pixel of the production map (`NYS_Wetlands_Prod`, `p027_focal_bin_p21` 3-seed ensemble, `ensemble_cal/`). Flux is constant within an ecoregion, so no per-pixel flux raster is needed. The map step only sums probability.

### Steps and scripts

| step | script | output |
|---|---|---|
| 1. Wetland area by HUC12 × ecoregion × NWI class × P bin, plus the same on the 267 labeled test patches | `R_Code_Analysis/GHG_Upscale_Area.R` (SLURM: `Shell_Scripts/submit_upscale_area.sh`) | `Data/Upscale/area_eco_huc12.csv`, `Data/Upscale/test_eco_patch.csv` |
| 2. Ecoregion mean fluxes (hierarchical bootstrap) and totals for every scenario | `R_Code_Analysis/GHG_Upscale_CH4.qmd` | `Data/Upscale/ch4_totals_scenarios.csv`, `ch4_summary_by_area.csv`, `ch4_by_ecoregion_main.csv` (both areas), `test_patch_area_accuracy.csv`, `ch4_flux_ecoregion.csv`, `wetland_area_ecoregion.csv`, `ch4_upscale_boot.rds` |
| 3. Comparison with UpCH4 and WAD2M | `R_Code_Analysis/GHG_UpCH4_Compare.qmd` | `Data/Upscale/upch4_comparison_totals.csv`, `upch4_comparison_ecoregion.csv`, `upch4_ny_by_year.csv`, `upch4_grid_wetland_fraction.csv`, `upch4_site_flux.csv` |

Step 1 records pixel counts and $\sum P$ for every combination, so expected area ($\sum P$), thresholded area (P ≥ 0.5), probability-band breakdowns and the exclusions below are all filters on its table. It checks exactly against `NYS_Wetlands_Prod/Analysis/area_crosstab_huc12.csv`: total, P ≥ 0.5 vs. WET, unmapped and per-NWI-class pixel counts all agree.

### What counts as wetland

**Since 2026-12-02: every pixel the map calls wetland, except saline ones.** The production map was trained on vegetated wetland (EMW/FSW/SSW) vs. upland, so its wetland class is vegetated wetland. Where it disagrees with NWI, the map is trusted. Separate GIS review found that NWI often codes emergent wetland as pond or lake. On the test patches, P ≥ 0.5 precision inside NWI pond polygons (0.74) and lake/river polygons (0.57) is close to that in pixels with no NWI polygon (0.67), which were always counted.

Excluded, because salinity suppresses CH4 and no site is tidal:
- NWI Estuarine and Marine Wetland (`estuarine_wet`).
- NWI Estuarine and Marine Deepwater (`estuarine_water`, split from `water` in step 1 on 2026-12-02).

Saline marsh with no NWI estuarine polygon can't be identified and stays in.

Sensitivities: the earlier extent (decided 2026-11-28) that also dropped map wetland inside NWI Lake, Riverine and Freshwater Pond polygons (`p50_veg`), and the full map extent including estuarine pixels (`p50_est`).

### Ecoregion fluxes: hierarchical bootstrap, not a back-transformed model

$\bar F_{eco}$ is estimated by a hierarchical bootstrap: resample sites within the ecoregion, then visits within each resampled site, and take the arithmetic mean. The reasons:
- **A total needs the mean, not the median.** The modeling notebooks fit `log(CH4 + c)`. Back-transforming a log-scale prediction gives a median. Converting it to a mean multiplies by about exp(σ²/2) ≈ 3.1 (σ² = 2.28), which is very sensitive to σ² estimated from 12 sites per ecoregion, to non-constant variance, and to the shift c. The site-mean flux has median 0.21 and mean 0.79 mmol m⁻² h⁻¹, so the choice matters by a factor of about 3–4.
- **Gamma or Tweedie GLMMs estimate the mean directly, but can't take the 4 negative site means without clamping them.** They would still estimate the between-ecoregion variance from only 4 ecoregions.
- **Resampling follows the study design** (12 sites per sampled ecoregion, 2 visits per site) and gives a distribution to carry into the totals.
- **Compute is not the reason.** An ecoregion-only model needs one number per ecoregion whichever estimator is used. The expensive step, summing the 1 m maps, is the same either way.

### Unsampled ecoregions

Five EPA ecoregions have no sites (North Central Appalachians, Erie Drift Plain, Atlantic Coastal Pine Barrens, Ridge and Valley, Northern Piedmont; 8.7% of NY land).
- **Main estimate (random-effect logic):** sampled ecoregions use only their own sites, which is a design-based stratified estimate with no shrinkage. Unsampled ecoregions get a draw from the population of ecoregions, through a three-level bootstrap (ecoregion → site → visit over the 4 sampled ecoregions). This carries the between-ecoregion spread into their uncertainty. With 4 ecoregions the top level is coarse.
- **Sensitivity 1:** each unsampled ecoregion takes its nearest sampled neighbor's flux (assignments to be confirmed with Level IV ecoregions).
- **Sensitivity 2:** random-effect predictions (BLUPs) for every ecoregion, which shrink the sampled ones toward the grand mean (about 49%, ICC = 0.08).

### Season and units

Fluxes are in mmol CH4 m⁻² h⁻¹ (× 16.04 mg mmol⁻¹). Chambers were run in daytime only. **Since 2026-12-02 the main case uses the full 24 h day** (night flux = day flux), following reviewer feedback; daily flux = hourly flux × 24. The earlier main case (decided 2026-11-28), **nighttime flux = 0**, is kept as a lower-bound sensitivity: daily flux = hourly flux × day length, from sunrise to sunset at the ecoregion's latitude (`R_Code_Analysis/upscale_daylength.R`, CBM model). That is 14.0–14.3 h on average over Jun–Sep, so night = 0 gives about 0.59 of the 24 h totals. `HEADLINE_DIEL` in `GHG_Upscale_CH4.qmd` switches between them. Nearly all visits were in Jun–Sep.
- **Main season: Jun–Sep, 122 days.** Emissions outside the season are taken as 0, which makes annual totals a lower bound for the cold season.
- **Sensitivity: May–Oct**, with May and October scaled down to reflect lower shoulder-month flux. UpCH4 puts May and October at about half the July–August rate in NY.

### Wetland area definitions

Step 1 totals after the exclusions (2026-11-28):

| definition | role | vegetated wetland |
|---|---|---|
| P ≥ 0.5 (mapped extent) | **headline** (from 2026-12-01) | 1.02 M ha |
| $\sum P$ | expected area, reported alongside with the same statistics | 1.31 M ha |
| $\sum P$ with P < 0.10 set to 0 | sensitivity (guards against over-counting) | 1.16 M ha |
| $\sum P$ × test-patch ratio (bands P ≥ 0.10) | upper bound | 1.45 M ha |

**Why P ≥ 0.5 is the headline (decided 2026-12-01).** At 1 m the map draws wetland boundaries directly, so a pixel is in the wetland or not, and the area is what lies inside those boundaries. Coarse products such as UpCH4 / WAD2M (0.25°) have to estimate a wetland fraction per cell; the 1 m map doesn't. `HEADLINE_AREA` in `GHG_Upscale_CH4.qmd` sets which definition is "main"; both are always reported.

Caveat kept from the earlier analysis: as an estimator of total area, P ≥ 0.5 is slightly biased low. On the 267 test patches of the statewide map, it misses 1.25 M px of true wetland below 0.5 and includes 0.60 M px of upland above 0.5, so it undercounts. $\sum P$ is 0.93 of the true wetland area there, and P ≥ 0.5 is 0.90. 21% of statewide $\sum P$ comes from pixels with P < 0.25. The test patches were placed around wetlands, so they can't show that these low probabilities hold far from wetlands. That is the reason for the P < 0.10 sensitivity check. The unsampled ecoregions hold 9.8% of $\sum P$.

### Uncertainty

Monte Carlo over (a) bootstrap draws of each ecoregion's mean flux and (b) the map's area-correction ratio (true wetland area ÷ $\sum P$), bootstrapped over the labeled test patches by region. Calibration holds statewide (1.01) but ranges from 0.90 to 1.22 by region. The binomial variance $\sum P(1-P)$ is not used, because it assumes independent pixels and map errors are strongly spatially correlated.

### Comparison with UpCH4

`Data/OtherGHG/upch4_v04_m1_mgCH4m2day_Aw.nc` (UpCH4 v0.4, monthly 2001–2018, 0.25°, mg m⁻² d⁻¹ per grid-cell area, wetland extent from WAD2M) and `Data/WAD2M/WAD2M_Mean.tif` (mean wetland fraction, same grid).
- **Like for like:** our Jun–Sep total is compared with UpCH4 summed over Jun–Sep. This doesn't depend on any winter assumption. UpCH4's cold-season share (about 22% Nov–Apr in NY) is reported next to our winter-zero annual total.
- **Area vs. flux:** WAD2M gives UpCH4's NY wetland area. Dividing UpCH4 by it gives flux per m² of wetland, so any gap splits into how much wetland each side counts and how much CH4 each m² emits.
- Both are summed with area weights over the NY polygon and over each ecoregion.
