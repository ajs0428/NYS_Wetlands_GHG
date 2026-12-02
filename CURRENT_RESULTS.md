# Current results

Status of the GHG flux modeling as of 2026-12-02. Project setup, data and
workflow are in `README.md`. This file covers only what the analyses found.
Sections 1–4 come from renders on 2026-11-25. The upscaling (section 0) comes from
renders of `GHG_Upscale_CH4.qmd` and `GHG_UpCH4_Compare.qmd` on 2026-12-02,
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
* **Diel (since 2026-12-02): full 24 h.** Chambers were daytime only; the
  daytime flux is applied to the whole day (night = day), following reviewer
  feedback. The earlier main case, night flux = 0 (each day counts its day
  length, a Jun–Sep mean of 14.0–14.3 h by ecoregion), is now the
  lower-bound sensitivity and gives 0.59× the 24 h totals.
* Flux outside the season is 0.
* **Wetland (since 2026-12-02): every pixel the map calls wetland, except
  saline ones.** The map's wetland class is vegetated wetland, and it is
  trusted over NWI. Pixels in NWI Estuarine and Marine Wetland or Deepwater
  polygons are excluded (0.009 M ha at P ≥ 0.5). Map wetland inside NWI
  lake, river and pond polygons (0.065 M ha) is now counted.
* **Area (since 2026-12-01):** the headline is the mapped extent, P ≥ 0.5.
  At 1 m the map draws wetland boundaries directly, unlike the 0.25° UpCH4 /
  WAD2M grid, which has to estimate a wetland fraction per cell. ΣP (expected
  area) is reported alongside, with the same statistics.

**Main estimate: 324 Gg CH4 over Jun–Sep (95% bootstrap interval 182–502),
on 1.08 M ha of mapped wetland, with 24 h flux.** With ΣP it is 420 Gg
(240–646). With night flux = 0 it would be 192 Gg (108–298; ΣP: 249). With
the earlier NWI-vegetated-only extent (1.02 M ha) it would be 303 Gg.

### Headline statistics (Jun–Sep, main flux, 24 h)

| | P ≥ 0.5 (headline) | ΣP |
|---|---|---|
| wetland area | 1.081 M ha | 1.379 M ha |
| total CH4 | 324 Gg (182–502) | 420 Gg (240–646) |
| flux per m² wetland | 246 mg m⁻² d⁻¹ (138–380) | 250 (142–384) |
| area-weighted chamber (daytime) flux | 0.638 mmol m⁻² h⁻¹ | 0.649 |
| areal emission per season | 30.0 g CH4 m⁻² | 30.5 |
| unsampled ecoregions: share of area / CH4 / bootstrap variance | 9.3% / 11.5% / 2.9% | 9.5% / 11.7% / 3.0% |

Ecoregion fluxes don't depend on the area definition, so flux per m² differs
only through how each definition spreads area among ecoregions. The two
statewide values are within 2% of each other. The intervals are flux
uncertainty only (the areas are fixed numbers).

### Wetland area

| definition | role | M ha |
|---|---|---|
| P ≥ 0.5 (mapped extent), saline NWI excluded | **headline** | 1.08 |
| ΣP | expected area, reported alongside | 1.38 |
| ΣP with P < 0.10 set to 0 | sensitivity | 1.23 |
| ΣP × test-patch ratio (bands P ≥ 0.10) | upper bound | 1.52 |
| P ≥ 0.5, NWI vegetated only (no NWI water/pond; the pre-2026-12-02 headline) | sensitivity | 1.02 |
| P ≥ 0.5, full map extent incl. estuarine/marine | sensitivity | 1.09 |

* What the P ≥ 0.5 extent is made of (M ha, by NWI class under the pixel):
  no NWI polygon 0.493, forested/shrub 0.416, emergent 0.104, lake/river
  0.047, pond 0.018, other 0.003 (used, 1.081); estuarine wetland 0.007 and
  estuarine/marine deepwater 0.001 (excluded).
* ΣP − P ≥ 0.5 = 0.30 M ha. ΣP adds 0.51 M ha from pixels below 0.5 (0.15 of
  it from P < 0.10) and counts 0.22 M ha less inside the P ≥ 0.5 extent.
* P ≥ 0.5 ÷ ΣP by ecoregion ranges from 0.63 (Northern Piedmont) and 0.69
  (Northern Allegheny Plateau) to 0.87 (Ridge and Valley). The extent is
  relatively larger in the low-flux Eastern Great Lakes Lowlands (0.83),
  which is why its statewide flux per m² is slightly lower.
* On the test patches (14 HUC12s, 95% interval over HUC12s):

  | | value | interval |
  |---|---|---|
  | P ≥ 0.5 precision | 0.89 | 0.83–0.93 |
  | P ≥ 0.5 recall | 0.81 | 0.69–0.89 |
  | P ≥ 0.5 area ÷ true wetland | 0.91 | 0.80–1.00 |
  | ΣP ÷ true wetland | 0.93 | 0.85–1.03 |

  By NWI class under the pixel, P ≥ 0.5 precision is 0.97 in NWI
  forested/shrub and emergent, 0.74 in NWI pond, 0.67 with no NWI polygon,
  0.57 in NWI lake/river and 0.83 in NWI estuarine wetland.
  P ≥ 0.5 misses 1.27 M px of true wetland and adds 0.66 M px of upland. Both
  definitions slightly undercount there. The test patches sit around
  wetlands, so they can't tell which is closer far from wetlands, where most
  of the difference lies.
* The 5 unsampled ecoregions hold 9.3% of the P ≥ 0.5 area (9.5% of ΣP).

### CH4 by ecoregion (main flux, Jun–Sep, 24 h)

| ecoregion | flux (mg m⁻² d⁻¹) | P ≥ 0.5 (k ha) | Gg | share | ΣP (k ha) | Gg |
|---|---|---|---|---|---|---|
| Northeastern Highlands | 350 | 312 | 133 | 41% | 390 | 167 |
| Eastern Great Lakes Lowlands | 108 | 444 | 59 | 18% | 539 | 71 |
| Northern Allegheny Plateau | 280 | 151 | 52 | 16% | 217 | 74 |
| Northeastern Coastal Zone | 483 | 74 | 43 | 13% | 101 | 60 |
| 5 unsampled (grand mean) | 305 | 100 | 37 | 12% | 132 | 49 |

Neighbor assignments (longest shared border): Erie Drift Plain → Eastern
Great Lakes Lowlands. North Central Appalachians → Northern Allegheny
Plateau. Ridge and Valley, Northern Piedmont and Atlantic Coastal Pine Barrens
→ Northeastern Coastal Zone.

### Sensitivity (P ≥ 0.5, Jun–Sep, 24 h unless noted, one change at a time)

| change | Gg | × main |
|---|---|---|
| unsampled = neighbor flux | 331 | 1.02 |
| BLUP shrinkage | 403 | 1.24 |
| area: ΣP | 420 | 1.30 |
| area: ΣP with P < 0.10 set to 0 | 372 | 1.15 |
| area: ΣP test-corrected (upper) | 463 | 1.43 |
| area: P ≥ 0.5, NWI vegetated only (no NWI water/pond) | 303 | 0.93 |
| area: P ≥ 0.5 incl. estuarine/marine | 328 | 1.01 |
| season May–Oct | 420 | 1.30 |
| diel: daylight only (night = 0) | 192 | 0.59 |
| wetland type reweighting (diagnostic) | 346 | 1.07 |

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
| Jun–Sep total (24 h) | 324 Gg (182–502) | 420 Gg (240–646) | 63 Gg (54–73 across years) | 5.1 (2.9–7.9) | 6.6 |
| Jun–Sep, daylight only (night = 0) | 192 | 249 | 63 | 3.0 | 3.9 |
| annual (ours winter = 0) | 324; May–Oct 420 | 420; May–Oct 545 | 106 Gg (94–113) | 3.1; 4.0 | 4.0; 5.1 |
| wetland area | 1.08 M ha | 1.38 M ha | 0.56 M ha (WAD2M) | 1.9 | 2.5 |
| Jun–Sep flux per m² wetland | 246 (138–380) mg m⁻² d⁻¹ | 250 (142–384) | 92 | 2.66 (1.50–4.11) | 2.70 |

* **With 24 h flux, flux per m² is the larger part of the gap**: area share
  of the log gap = 0.40 for P ≥ 0.5 (ΣP 0.47; it was 0.57 / 0.64 with
  night = 0 and the NWI-vegetated extent). The flux-per-m² ratio's bootstrap
  interval (1.50–4.11) doesn't include 1. Across the 12 Jun–Sep 24 h
  scenarios, ours is 324–564 Gg, 5.1–8.9× UpCH4; the P ≥ 0.5 headline is the
  low end.
* UpCH4 puts 22% of NY's annual CH4 in Nov–Apr. Our winter-zero annual
  figure leaves that out.
* **By ecoregion (P ≥ 0.5, 24 h):**
  * Eastern Great Lakes Lowlands: flux per m² matches UpCH4's (1.03×), so
    its whole gap (2.7×) is wetland area (2.6×).
  * Northeastern Highlands: area is close to WAD2M (1.26×), so its gap (5.1×)
    is mostly flux per m² (4.0×).
  * Northern Allegheny Plateau and Northeastern Coastal Zone: area 1.7–2.3×,
    flux per m² 4.1–4.5×.
* **Our median visit is close to UpCH4; our mean is 4× it.** At the same
  cell and calendar month, with 24 h flux, the medians are 81 (ours) and 90
  (UpCH4) mg m⁻² d⁻¹, and the means 302 and 75; 57% of visits are above
  UpCH4's cell value. The flux gap comes from the heavy upper tail of the
  chamber data. (With night = 0 the medians were 49 vs. 90.)

### Where our map and WAD2M disagree (`GHG_UpCH4_Compare.qmd` §4)

NWI vegetated wetland (FSW + EMW, read on the same 1 m grid) is the
independent reference. 219 cells at least half in NY.

| pair, per 0.25° cell | Spearman ρ | median ratio | ratio of totals |
|---|---|---|---|
| ours P ≥ 0.5 vs. WAD2M | 0.29 | 2.85 | 1.76 |
| ours P ≥ 0.5 vs. NWI | 0.88 | 1.46 | 1.35 |
| ours ΣP vs. WAD2M | 0.28 | 3.72 | 2.22 |
| ours ΣP vs. NWI | 0.87 | 1.84 | 1.70 |
| WAD2M vs. NWI | 0.37 | 0.57 | 0.77 |

* **Our map puts wetland where NWI does. WAD2M mostly doesn't.** That
  explains the weak agreement between our map and WAD2M on location.
  WAD2M's pattern matches NWI open water no better (ρ = 0.33).
* **Area budget over the 219 cells (M ha):**

  | | ours | NWI | WAD2M | ours − WAD2M | ours − NWI | NWI − WAD2M | share of gap above NWI |
  |---|---|---|---|---|---|---|---|
  | P ≥ 0.5 | 1.02 | 0.76 | 0.58 | 0.44 | 0.26 | 0.18 | 60% |
  | ΣP | 1.29 | 0.76 | 0.58 | 0.71 | 0.53 | 0.18 | 75% |

  "NWI" here is NWI vegetated wetland, so ours − NWI now includes the
  0.06 M ha of map wetland inside NWI lake/river/pond polygons. With the
  mapped extent, 60% of the area gap to WAD2M is wetland our map finds
  beyond NWI vegetated polygons and 40% is wetland NWI has that WAD2M
  misses. Of the P ≥ 0.5 extent, 0.45 M ha (45%) has no NWI polygon (ΣP:
  0.73 M ha, 57%).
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
  −0.91 for P ≥ 0.5, −0.94 for ΣP). Its positive correlate is the share of
  ours outside NWI (ρ = 0.31 / 0.36).
* **Not quantified:**
  * chamber vs. eddy covariance footprint
  * UpCH4 having few training towers in northeastern forested wetlands
  * WAD2M missing small and forested wetlands
  * The diel cycle: 24 h (night = day, main) is an upper bound if CH4 flux
    drops at night, and night = 0 the lower bound. No nighttime chamber
    data constrain where between them NY wetlands sit.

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
  * Saline marsh with no NWI estuarine polygon can't be excluded with the
    current inputs. A salinity or tidal layer (e.g. NOAA C-CAP estuarine
    classes, or a distance-to-tidal-water buffer on Long Island) would close
    that gap.
  * Decide whether to report a cold-season share next to the winter-zero
    annual total. Diel: the 24 h assumption is applied (2026-12-02); night = 0 is the lower-bound sensitivity.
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
