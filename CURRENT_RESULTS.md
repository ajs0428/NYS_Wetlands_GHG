# Current results

Status of the GHG flux modeling as of 2026-11-28. Project setup, data and
workflow are in `README.md`. This file covers only what the analyses found.
Sections 1–4 come from renders on 2026-11-25. The upscaling (section 0) comes from
renders of `GHG_Upscale_CH4.qmd` and `GHG_UpCH4_Compare.qmd` on 2026-11-28,
from `GHG_Upscale_Area.R` (SLURM job 815578). Re-render a notebook to
update its numbers.

## Bottom line

**Upscale CH4 by EPA Level III ecoregion. Don't use the more complex
site-covariate models to upscale.**

* Ecoregion matches how the study was designed (12 sites in each of 4
  sampled ecoregions), and statewide polygons for it exist
  (`Data/Ecoregions/NY_ECO_L3_6347.gpkg`). It is the only model tested that
  predicts held-out sites at least as well as the overall mean.
* Ecoregion alone is a weak model, though: in-sample R² = 0.12, F-test
  p = 0.12. Its value is that it holds up out of sample, not that it predicts
  well.
* Models with raster and climate covariates fit the 48 sites much better
  (R² 0.25–0.46, lower AICc). But every one of them predicts held-out sites
  **worse than the mean** (negative cross-validated R²), or depends on a
  single site with leverage near 1. Their apparent skill doesn't carry over
  to new sites, so they would be a poor basis for statewide maps.

All CH4 results are for site-mean CH4 (mean of the 2 sampling rounds,
n = 48), modeled as `log(CH4 + c)` with c = 0.031 (4 of the 48 site means
are negative). Predictive R² uses the training-fold mean as its baseline, so
R² ≤ 0 means a model predicts no better than that mean.

## 0. Statewide CH4 upscaling (`GHG_Upscale_Area.R`, `GHG_Upscale_CH4.qmd`, `GHG_UpCH4_Compare.qmd`)

The design and its reasons are in `README.md` ("CH4 upscaling"). In short:
ecoregion arithmetic mean flux from a hierarchical bootstrap (sites, then
visits), × ΣP wetland area from the calibrated 1 m p027 map, × Jun–Sep
flux-hours.
* **Nighttime flux is 0** (chambers were daytime only), so each day counts its
  day length, a Jun–Sep mean of 14.0–14.3 h by ecoregion, not 24 h.
* Flux outside the season is 0.
* Only vegetated freshwater wetland counts (NWI water, pond and
  estuarine/marine pixels excluded).

**Main estimate: 235 Gg CH4 over Jun–Sep (95% bootstrap interval 133–360).**
With night flux = day flux (24 h) it would be 396 Gg.

### Wetland area

| definition | role | M ha |
|---|---|---|
| ΣP | main | 1.31 |
| ΣP with P < 0.10 set to 0 | sensitivity | 1.16 |
| P ≥ 0.5 (mapped extent) | conservative lower bound | 1.02 |
| ΣP × test-patch ratio (bands P ≥ 0.10) | upper bound | 1.45 |

* ΣP is the better estimate of total area. On the test patches of the
  statewide map, P ≥ 0.5 misses 1.25 M px of true wetland below 0.5 and adds
  0.60 M px of upland above it. ΣP comes to 0.93 of the true wetland area
  there, and P ≥ 0.5 to 0.90.
* Probabilities are slightly underconfident in every band on the test patches
  (P < 0.05: mean P 0.012, observed 0.023). The test patches sit around
  wetlands, so this isn't used to raise the main area.
* The 5 unsampled ecoregions hold 9.7% of ΣP.

### CH4 by ecoregion (main)

| ecoregion | ΣP (k ha) | Jun–Sep mean flux (mg m⁻² d⁻¹) | Gg, Jun–Sep | share |
|---|---|---|---|---|
| Northeastern Highlands | 365 | 208 | 92 | 39% |
| Northern Allegheny Plateau | 202 | 165 | 41 | 17% |
| Eastern Great Lakes Lowlands | 517 | 64 | 41 | 17% |
| Northeastern Coastal Zone | 96 | 285 | 33 | 14% |
| 5 unsampled (grand mean) | 127 | 179 | 28 | 12% |

The unsampled ecoregions are 12% of the total and 3% of its bootstrap
variance. Neighbor assignments (longest shared border): Erie Drift Plain →
Eastern Great Lakes Lowlands. North Central Appalachians → Northern Allegheny
Plateau. Ridge and Valley, Northern Piedmont and Atlantic Coastal Pine Barrens
→ Northeastern Coastal Zone.

### Sensitivity (Jun–Sep, night = 0 unless noted, one change at a time)

| change | Gg | × main |
|---|---|---|
| unsampled = neighbor flux | 241 | 1.02 |
| area: P < 0.10 set to 0 | 207 | 0.88 |
| area: P ≥ 0.5 | 179 | 0.76 |
| area: test-corrected (upper) | 261 | 1.11 |
| BLUP shrinkage | 288 | 1.23 |
| season May–Oct | 297 | 1.26 |
| diel: night = day (24 h) | 396 | 1.69 |
| wetland type reweighting (diagnostic) | 250 | 1.06 |

* **BLUP raises the total.** On the arithmetic scale, between-ecoregion
  variance estimates as 0, so shrinkage pools every ecoregion to the
  statewide mean. That lifts the low-flux, largest-area Eastern Great Lakes
  Lowlands from 0.28 to 0.79 mmol m⁻² h⁻¹. The no-shrinkage main estimate is
  the more conservative.
* **Three high-flux SS sites have the most influence.** Dropping one lowers the
  total by 15% (ADKG24-SH3266), 12% (NYWG24-GL1277) or 10% (ADKG24-VI3303).
* **The balanced type design doesn't noticeably bias the total.** Reweighting
  to the NWI emergent vs. forested/shrub mix gives 1.06×.

### Comparison with UpCH4 v0.4

| | ours (night = 0) | UpCH4 (2001–2018) | ratio |
|---|---|---|---|
| Jun–Sep total | 235 Gg (133–360) | 63 Gg (54–73 across years) | 3.7 (6.2 with 24 h) |
| annual (ours winter = 0) | 235 Gg; May–Oct 297 | 106 Gg (94–113) | 2.2; 2.8 |
| wetland area | 1.31 M ha (ΣP) | 0.56 M ha (WAD2M) | 2.3 |
| Jun–Sep flux per m² wetland | 147 mg m⁻² d⁻¹ | 92 | 1.6 |

* **With night = 0, area is most of the gap** (area share of the log gap =
  0.64, up from 0.46 with 24 h). Across the 12 Jun–Sep night-zero scenarios,
  ours is 2.8–5.0× UpCH4.
* UpCH4 puts 22% of NY's annual CH4 in Nov–Apr. Our winter-zero annual
  figure leaves that out.
* **By ecoregion:**
  * Eastern Great Lakes Lowlands: flux per m² is now *below* UpCH4's (0.61×),
    so its whole gap (1.9×) is wetland area (3.1×).
  * Northeastern Highlands, Northern Allegheny Plateau and Northeastern
    Coastal Zone: flux per m² is 2.4–2.6× UpCH4's.
* **Our median visit is below UpCH4; our mean is above it.** At the same
  cell and calendar month, with night = 0 (day length 11.7–15.5 h per visit),
  the medians are 49 (ours) and 90 (UpCH4) mg m⁻² d⁻¹, and the means 178
  and 75. The remaining flux gap comes from the heavy upper tail of the chamber
  data.
* **Wetland location agrees only weakly with WAD2M.** Per 0.25° cell, our ΣP
  fraction and WAD2M's correlate at Spearman ρ = 0.27 (219 cells at least
  half in NY), with a median ratio of 3.5.

### Where our map and WAD2M disagree (`GHG_UpCH4_Compare.qmd` §4)

NWI vegetated wetland (FSW + EMW, read on the same 1 m grid) is the
independent reference.

| pair, per 0.25° cell | Spearman ρ | ratio of totals |
|---|---|---|
| ours ΣP vs. NWI | 0.86 | 1.61 |
| ours P ≥ 0.5 vs. NWI | 0.88 | 1.26 |
| WAD2M vs. NWI | 0.37 | 0.77 |
| ours ΣP vs. WAD2M | 0.27 | 2.10 |

* **Our map puts wetland where NWI does. WAD2M mostly doesn't.** That
  explains the weak agreement between our map and WAD2M on location.
  WAD2M's pattern matches NWI open water no better (ρ = 0.33).
* **Area budget over the 219 cells:** ours 1.22 M ha, NWI 0.76, WAD2M 0.58.
  The 0.64 M ha gap between ours and WAD2M splits into:

  | part | M ha | share of the gap |
  |---|---|---|
  | ours above NWI | 0.46 | 72% |
  | NWI above WAD2M | 0.18 | 28% |

  So most of the area gap is wetland our map finds outside NWI. 0.73 M ha
  (60%) of our ΣP has no NWI polygon, and 0.26 M ha comes from pixels with
  P < 0.25. Whether that extra wetland is real decides most of the area gap.
* **Where ours exceeds WAD2M most:**
  * The St. Lawrence and Lake Ontario lowlands (Squeak Brook, Pike Creek,
    Madrid–Grass River, Three Mile Creek) and the western Adirondack
    foothills.
  * WAD2M gives these cells 0–9% wetland where NWI has 4–19% and our map
    15–28%, with 35–82% of ours outside NWI polygons.
  * A small, unaccounted-for share of our ΣP (10–21%) comes from P < 0.25
    pixels there.
* **Where WAD2M exceeds ours:**
  * Adirondack and Lake George cells (Sacandaga, Miami River, Cold River,
    Poultney River), the Croton and Hudson Highlands, and Westchester/NYC.
  * WAD2M gives them 12–18%, against 0.3–8% NWI vegetated and 2–6% NWI open
    water.
  * Open water doesn't explain WAD2M's high values there.
* **First check on the outside-NWI wetland (test patches, 14 HUC12s):**
  * Outside NWI polygons, ΣP equals the labeled wetland area (true ÷ ΣP =
    1.00). Inside NWI vegetated polygons, the ratio is 1.11. So in area terms,
    ΣP outside NWI is not inflated there.
  * Pixel precision is lower outside NWI: 0.67 at P ≥ 0.5, against 0.97
    inside.
  * The ratio varies widely by test HUC12 (0.20–1.87, median 0.92).
  * Outside-NWI land is 29% of ΣP on the test patches but 60% statewide, so
    the test set covers it thinly.
* The log ratio is driven by WAD2M, not by our map (ρ with WAD2M fraction
  −0.93, with our fraction −0.01). Its positive correlate is the share of
  ours outside NWI (ρ = 0.33).
* **Not quantified:**
  * chamber vs. eddy covariance footprint
  * UpCH4 having few training towers in northeastern forested wetlands
  * WAD2M missing small and forested wetlands
  * Night = 0 is a lower bound on the diel cycle, and night = day the upper
    bound.

## 1. Choosing the upscaling model (`GHG_Model_SiteMeans.qmd`)

### Model comparison (CH4)

| Model | k | dAICc | R² (in-sample) | cvR² LOO | cvR² spatial (25 km) | cvR² leave-ecoregion-out |
|---|---|---|---|---|---|---|
| null | 2 | 6.2 | 0 | 0 | 0 | 0 |
| `Ecoregion` (fixed) | 5 | 7.1 | 0.12 | 0.00 | −0.14 | 0.00 |
| `(1 \| Ecoregion)` | 3 | 8.1 | 0.08 (cond.) | −0.01 | −0.08 | 0.00 |
| `Ecoregion + WETprob × DMV_sd + GEO_modefrac` | 9 | **0.0** | **0.40** | −0.10 | −0.07 | −0.13 |
| same, ecoregion random | 7 | 2.4 | 0.24 marg. / 0.37 cond. | −0.28 | −0.19 | −0.12 |
| covariates only, no ecoregion | 6 | 1.8 | 0.26 | −0.77 | −0.79 | −0.14 |

AICc and in-sample R² favor the complex model. Every cross-validation scheme
says it predicts new sites worse than the ecoregion-only model, and worse
than the mean.

### Ecoregion effects

* Ecoregion means on the model scale range from −2.20 (Eastern Great Lakes
  Lowlands, lowest) to −0.78 (Northeastern Highlands). Back-transformed,
  that is median flux of about 0.08 to 0.43 in `CH4_avg` units.
* There is little between-ecoregion variance. The REML estimate is τ² = 0.20
  against a residual variance of 2.28 (ICC = 0.08). The profile 95% interval
  for τ includes 0, and the LRT against the null gives p = 0.27. τ is
  estimated from only 4 ecoregions, so it is poorly determined.
* Fixed vs. random ecoregion: the random effect shrinks each ecoregion mean
  about 49% of the way toward the grand mean. For wetlands in unsampled
  ecoregions, both versions predict −1.30 on the model scale (about 0.24
  median flux). The random-effect version also supplies a variance for those
  areas, which the fixed version can't.
* The 5 unsampled EPA ecoregions cover 10,891 km², 8.7% of NY land area
  (North Central Appalachians, Erie Drift Plain, Atlantic Coastal Pine
  Barrens, Ridge and Valley, Northern Piedmont).

### Why the complex model is a poor upscaling choice

* **It doesn't hold out of sample.** In-sample R² is 0.40 (adjusted 0.30),
  but cross-validated R² is negative under all three schemes. The fixed
  formula came out of the dredge search, so even these CV numbers are
  optimistic.
* **One site drives it.** ADKG24-AR3235 (WETprob = 0.19, DMV_sd = 0.57, both
  extreme) has leverage 0.98 and Cook's D 2.7. Without that site, the
  WETprob × DMV_sd interaction is no longer significant (p goes from 0.006
  to 0.16). Its LOO cvR² goes from −0.10 to 0.16, so the fitted surface is
  largely the shape of this one site.
* **The covariates partly stand in for ecoregion.** Ecoregion still adds to
  the covariates (F-test p = 0.03), and the covariates add to ecoregion
  (p = 0.003) in-sample. Without ecoregion, the covariates' LOO cvR² falls
  to −0.77.
* **Residual spatial autocorrelation is weak either way.** For the
  ecoregion model, Moran's I = 0.16 (p = 0.11, neighbors within 25 km). The
  complex models show slightly negative I. So spatial dependence doesn't
  decide between the models.

## 2. All-subsets selection (`GHG_Dredge.qmd`)

Dredge was run over a screened pool of 22 predictors (10 m window raster
statistics plus PRISM and ERA5 climate; VIF < 10; pairs with |ρ| ≥ 0.7 kept
apart). It fit 30,153 models of up to 5 terms per gas.

| Response | Best model | In-sample R² | Gain over null (AICc) | Permutation p | Nested LOO cvR² |
|---|---|---|---|---|---|
| CH4 | `DMV_sd + NDVI_lo_sd + era5_tmean_14d` | 0.25 | 6.6 | 0.30 | **−0.75** |
| CO2 | `CHM_mean + NDVI_mean + NDWI_lo_mean + prism_ppt_annual + era5_ppt_14d` | 0.56 | 26.9 | **0.01** | **−0.10** |

* **CH4: no signal beyond chance.** A search over shuffled responses finds a
  best model this good 30% of the time. Once the selection step is
  cross-validated, the chosen models predict much worse than the mean. The
  top set has 14 models within 2 AICc and no clear winner. DMV_sd (the SD of
  microtopographic depth) is in all 14, and in the best model of at least 45
  of the 48 CV folds, which makes it the most consistent CH4 predictor.
* **CO2: a real signal that doesn't predict.** The permutation test passes
  (p = 0.01), and CHM_mean plus precipitation terms recur across folds. But
  nested CV is still negative.
* **Hand-picked 3-way candidate** `DMV_sd * WETprob_mean * era5_tmean_14d`:
  in-sample R² = 0.46, cvR² of 0.02–0.09 across LOO, spatial and
  leave-ecoregion-out CV. The search-adjusted permutation test gives
  p = 0.075: the best of 1,540 screened 3-way models on shuffled data has a
  median R² of 0.39. The same high-leverage site (ADKG24-AR3235, leverage
  0.98) sits under the fitted surface.

## 3. Visit-level models with a site random effect (`GHG_Model_SiteRanef.qmd`)

This notebook keeps both visits (n = 96) with `(1 | Site_ID)`, and splits
weather into a site-mean part and a within-site deviation part. Its render
had not finished when this file was written (lmer dredge plus restricted
permutations). Results are still to be added.

## 4. Exploratory analysis (`GHG_Raster_EDA.qmd`)

* **Univariate CH4 signals are weak.** The strongest are DEM_sd_30m
  (ρ = −0.43), DEM_sd_10m (−0.38), DMV_sd_10m (−0.35) and WETprob_mean_10m
  (+0.33). None survives Benjamini–Hochberg correction (all p_BH ≥ 0.16).
* **CO2 tracks vegetation.** NDVI_mean is ρ ≈ +0.52 to +0.56 across windows
  and NDWI_mean ≈ −0.46 to −0.52, all with p_BH ≤ 0.011. CHM_mean is about
  +0.30.
* **Climate:** CO2 relates to 14-day ERA5 precipitation (ρ = −0.49) and its
  anomaly (−0.51), and to PRISM annual temperature (+0.36 to +0.40). These
  are significant after BH. No climate variable relates to CH4 after BH (best
  is PRISM month precipitation, ρ = 0.29, p_BH = 0.32). Climate has been of
  limited use for the CH4 model.
* **Collinearity:** within a window, about 15 of 22 raster predictors can be
  kept with VIF < 5. Strongly paired variables are WETprob mean/SD
  (ρ = −0.92), CHM mean/SD (0.89), NDVI/NDWI (|ρ| ≈ 0.85), DEM_sd/DMV_sd
  (0.82) and twi_mean/HAND_sd (−0.81). Temperature variables are nearly
  redundant within and across PRISM and ERA5.
* **Extraction quality:** windows are essentially complete (validfrac ≥
  0.999). Points sit at most about 6 m from their 10 m cell center.

## Open questions and next steps

* **Upscaling, still to do:**
  * Decide whether to report a cold-season share next to the winter-zero
    annual total. The diel correction (night = 0) is applied.
  * Check with Level IV ecoregions whether the neighbor assignments make
    sense.
  * Check whether the wetland our map finds outside NWI (0.73 M ha) is real:
    test-patch precision outside NWI, and a look in the webmap at the
    St. Lawrence lowland cells.
* **CO2:** a predictive model has not been chosen. The vegetation and
  precipitation signals are real but don't cross-validate yet. An
  ecoregion-only comparison like the CH4 one hasn't been run.
* **Complex model as a sensitivity check:** if it is reported next to the
  upscaled estimate, compare the covariate ranges at the 48 sites with
  statewide wetland pixels first, given how much one site shapes the fit.
