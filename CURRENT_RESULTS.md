# Current results

Status of the GHG flux modeling as of 2026-12-01. Project setup, data and
workflow are in `README.md`. This file covers only what the analyses found.
Sections 1–4 come from renders on 2026-11-25. The upscaling (section 0) comes from
renders of `GHG_Upscale_CH4.qmd` and `GHG_UpCH4_Compare.qmd` on 2026-12-01,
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
visits) × wetland area from the calibrated 1 m p027 map × Jun–Sep
flux-hours.
* **Nighttime flux is 0** (chambers were daytime only), so each day counts its
  day length, a Jun–Sep mean of 14.0–14.3 h by ecoregion, not 24 h.
* Flux outside the season is 0.
* Only vegetated freshwater wetland counts (NWI water, pond and
  estuarine/marine pixels excluded).
* **Area (since 2026-12-01):** the headline is the mapped extent, P ≥ 0.5.
  At 1 m the map draws wetland boundaries directly, unlike the 0.25° UpCH4 /
  WAD2M grid, which has to estimate a wetland fraction per cell. ΣP (expected
  area) is reported alongside, with the same statistics.

**Main estimate: 179 Gg CH4 over Jun–Sep (95% bootstrap interval 101–278),
on 1.02 M ha of mapped wetland.** With ΣP it is 235 Gg (134–361). With night
flux = day flux (24 h) it would be 303 Gg (ΣP: 396).

### Headline statistics (Jun–Sep, main flux, night = 0)

| | P ≥ 0.5 (headline) | ΣP |
|---|---|---|
| wetland area | 1.017 M ha | 1.305 M ha |
| total CH4 | 179 Gg (101–278) | 235 Gg (134–361) |
| flux per m² wetland | 145 mg m⁻² d⁻¹ (81–224) | 147 (84–227) |
| area-weighted daytime flux | 0.635 mmol m⁻² h⁻¹ | 0.646 |
| areal emission per season | 17.7 g CH4 m⁻² | 18.0 |
| unsampled ecoregions: share of area / CH4 / bootstrap variance | 9.4% / 11.6% / 2.9% | 9.7% / 11.8% / 3.1% |

Ecoregion fluxes don't depend on the area definition, so flux per m² differs
only through how each definition spreads area among ecoregions. The two
statewide values are within 2% of each other. The intervals are flux
uncertainty only (the areas are fixed numbers).

### Wetland area

| definition | role | M ha |
|---|---|---|
| P ≥ 0.5 (mapped extent) | **headline** | 1.02 |
| ΣP | expected area, reported alongside | 1.31 |
| ΣP with P < 0.10 set to 0 | sensitivity | 1.16 |
| ΣP × test-patch ratio (bands P ≥ 0.10) | upper bound | 1.45 |

* ΣP − P ≥ 0.5 = 0.29 M ha. ΣP adds 0.49 M ha from pixels below 0.5 (0.14 of
  it from P < 0.10) and counts 0.20 M ha less inside the P ≥ 0.5 extent.
* P ≥ 0.5 ÷ ΣP by ecoregion ranges from 0.62 (Northern Piedmont) and 0.68
  (Northern Allegheny Plateau) to 0.86 (Ridge and Valley). The extent is
  relatively larger in the low-flux Eastern Great Lakes Lowlands (0.82),
  which is why its statewide flux per m² is slightly lower.
* On the test patches (14 HUC12s, 95% interval over HUC12s):

  | | value | interval |
  |---|---|---|
  | P ≥ 0.5 precision | 0.90 | 0.84–0.94 |
  | P ≥ 0.5 recall | 0.81 | 0.69–0.90 |
  | P ≥ 0.5 area ÷ true wetland | 0.90 | 0.79–0.99 |
  | ΣP ÷ true wetland | 0.93 | 0.84–1.03 |

  P ≥ 0.5 misses 1.25 M px of true wetland and adds 0.60 M px of upland. Both
  definitions slightly undercount there. The test patches sit around
  wetlands, so they can't tell which is closer far from wetlands, where most
  of the difference lies.
* The 5 unsampled ecoregions hold 9.4% of the P ≥ 0.5 area (9.7% of ΣP).

### CH4 by ecoregion (main flux, Jun–Sep)

| ecoregion | flux (mg m⁻² d⁻¹) | P ≥ 0.5 (k ha) | Gg | share | ΣP (k ha) | Gg |
|---|---|---|---|---|---|---|
| Northeastern Highlands | 208 | 290 | 74 | 41% | 365 | 92 |
| Eastern Great Lakes Lowlands | 64 | 425 | 33 | 19% | 517 | 41 |
| Northern Allegheny Plateau | 165 | 137 | 28 | 15% | 202 | 41 |
| Northeastern Coastal Zone | 285 | 69 | 24 | 13% | 96 | 33 |
| 5 unsampled (grand mean) | 179 | 96 | 21 | 12% | 127 | 28 |

Neighbor assignments (longest shared border): Erie Drift Plain → Eastern
Great Lakes Lowlands. North Central Appalachians → Northern Allegheny
Plateau. Ridge and Valley, Northern Piedmont and Atlantic Coastal Pine Barrens
→ Northeastern Coastal Zone.

### Sensitivity (P ≥ 0.5, Jun–Sep, night = 0 unless noted, one change at a time)

| change | Gg | × main |
|---|---|---|
| unsampled = neighbor flux | 184 | 1.02 |
| BLUP shrinkage | 224 | 1.25 |
| area: ΣP | 235 | 1.31 |
| area: ΣP with P < 0.10 set to 0 | 207 | 1.15 |
| area: ΣP test-corrected (upper) | 261 | 1.45 |
| season May–Oct | 227 | 1.26 |
| diel: night = day (24 h) | 303 | 1.69 |
| wetland type reweighting (diagnostic) | 192 | 1.07 |

* **BLUP raises the total.** On the arithmetic scale, between-ecoregion
  variance estimates as 0, so shrinkage pools every ecoregion to the
  statewide mean. That lifts the low-flux, largest-area Eastern Great Lakes
  Lowlands from 0.28 to 0.79 mmol m⁻² h⁻¹. The no-shrinkage main estimate is
  the more conservative.
* **Three high-flux SS sites have the most influence.** Dropping one lowers the
  P ≥ 0.5 total by 16% (ADKG24-SH3266), 11% (NYWG24-GL1277) or 11%
  (ADKG24-VI3303); nearly the same for ΣP.
* **The balanced type design doesn't noticeably bias the total.** Reweighting
  to the NWI emergent vs. forested/shrub mix gives 1.07× (ΣP 1.06×).

### Comparison with UpCH4 v0.4

| | ours, P ≥ 0.5 | ours, ΣP | UpCH4 (2001–2018) | ratio, P ≥ 0.5 | ratio, ΣP |
|---|---|---|---|---|---|
| Jun–Sep total | 179 Gg (101–278) | 235 Gg (134–361) | 63 Gg (54–73 across years) | 2.8 (1.6–4.4) | 3.7 |
| Jun–Sep, 24 h | 303 | 396 | 63 | 4.8 | 6.2 |
| annual (ours winter = 0) | 179; May–Oct 227 | 235; May–Oct 297 | 106 Gg (94–113) | 1.7; 2.1 | 2.2; 2.8 |
| wetland area | 1.02 M ha | 1.31 M ha | 0.56 M ha (WAD2M) | 1.8 | 2.3 |
| Jun–Sep flux per m² wetland | 145 (81–224) mg m⁻² d⁻¹ | 147 (84–227) | 92 | 1.57 (0.88–2.42) | 1.59 |

* **With P ≥ 0.5, the gap splits about evenly**: area share of the log gap =
  0.57 (ΣP 0.64). The flux-per-m² ratio barely changes with the area
  definition; what changes is the area ratio (1.8 vs. 2.3). The flux ratio's
  bootstrap interval includes 1. Across the 12 Jun–Sep night-zero scenarios,
  ours is 2.8–5.0× UpCH4; the P ≥ 0.5 headline is the low end.
* UpCH4 puts 22% of NY's annual CH4 in Nov–Apr. Our winter-zero annual
  figure leaves that out.
* **By ecoregion (P ≥ 0.5):**
  * Eastern Great Lakes Lowlands: flux per m² is *below* UpCH4's (0.61×), so
    its whole gap (1.6×) is wetland area (2.5×).
  * Northeastern Highlands: area is close to WAD2M (1.17×), so its gap (2.8×)
    is mostly flux per m² (2.4×).
  * Northern Allegheny Plateau and Northeastern Coastal Zone: area 1.5–2.1×,
    flux per m² 2.4–2.6×.
* **Our median visit is below UpCH4; our mean is above it.** At the same
  cell and calendar month, with night = 0 (day length 11.7–15.5 h per visit),
  the medians are 49 (ours) and 90 (UpCH4) mg m⁻² d⁻¹, and the means 178
  and 75. The flux gap comes from the heavy upper tail of the chamber data.

### Where our map and WAD2M disagree (`GHG_UpCH4_Compare.qmd` §4)

NWI vegetated wetland (FSW + EMW, read on the same 1 m grid) is the
independent reference. 219 cells at least half in NY.

| pair, per 0.25° cell | Spearman ρ | median ratio | ratio of totals |
|---|---|---|---|
| ours P ≥ 0.5 vs. WAD2M | 0.29 | 2.63 | 1.65 |
| ours P ≥ 0.5 vs. NWI | 0.88 | 1.39 | 1.26 |
| ours ΣP vs. WAD2M | 0.27 | 3.49 | 2.10 |
| ours ΣP vs. NWI | 0.86 | 1.74 | 1.61 |
| WAD2M vs. NWI | 0.37 | 0.57 | 0.77 |

* **Our map puts wetland where NWI does. WAD2M mostly doesn't.** That
  explains the weak agreement between our map and WAD2M on location.
  WAD2M's pattern matches NWI open water no better (ρ = 0.33).
* **Area budget over the 219 cells (M ha):**

  | | ours | NWI | WAD2M | ours − WAD2M | ours − NWI | NWI − WAD2M | share of gap above NWI |
  |---|---|---|---|---|---|---|---|
  | P ≥ 0.5 | 0.95 | 0.76 | 0.58 | 0.38 | 0.20 | 0.18 | 53% |
  | ΣP | 1.22 | 0.76 | 0.58 | 0.64 | 0.46 | 0.18 | 72% |

  With the mapped extent, the area gap to WAD2M is about half wetland our map
  finds beyond NWI and half wetland NWI has that WAD2M misses. Of the
  P ≥ 0.5 extent, 0.45 M ha (47%) has no NWI polygon (ΣP: 0.73 M ha, 60%).
* **Where ours exceeds WAD2M most:** the St. Lawrence and Lake Ontario
  lowlands (Squeak Brook, Three Mile Creek, Pike Creek, Oswegatchie,
  Madrid–Grass River, Great Chazy) and the western Adirondack foothills.
  WAD2M gives these cells 0–9% wetland, where NWI has 4–19% and our P ≥ 0.5
  map 12–25%, with 23–79% of ours outside NWI polygons.
* **Where WAD2M exceeds ours:** Adirondack and Lake George cells (Sacandaga,
  Miami River, Cold River, Poultney River), the Croton and Hudson Highlands,
  and Westchester/NYC. WAD2M gives them 12–18%, against 0.3–8% NWI vegetated
  and 2–6% NWI open water.
* **First check on the outside-NWI wetland (test patches, 14 HUC12s):**
  * Outside NWI polygons, ΣP equals the labeled wetland area (true ÷ ΣP =
    1.00). Inside NWI vegetated polygons, the ratio is 1.11.
  * Pixel precision is lower outside NWI: 0.67 at P ≥ 0.5, against 0.97
    inside.
  * The ratio varies widely by test HUC12 (0.20–1.87, median 0.92).
  * Outside-NWI land is 29% of ΣP on the test patches but 60% statewide, so
    the test set covers it thinly.
* The log ratio is driven by WAD2M, not by our map (ρ with WAD2M fraction
  −0.90 for P ≥ 0.5, −0.93 for ΣP). Its positive correlate is the share of
  ours outside NWI (ρ = 0.29 / 0.33).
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
  * Check whether the wetland our map finds outside NWI (0.45 M ha at
    P ≥ 0.5, 0.73 M ha of ΣP) is real:
    test-patch precision outside NWI, and a look in the webmap at the
    St. Lawrence lowland cells.
* **CO2:** a predictive model has not been chosen. The vegetation and
  precipitation signals are real but don't cross-validate yet. An
  ecoregion-only comparison like the CH4 one hasn't been run.
* **Complex model as a sensitivity check:** if it is reported next to the
  upscaled estimate, compare the covariate ranges at the 48 sites with
  statewide wetland pixels first, given how much one site shapes the fit.
