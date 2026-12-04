# Northern leopard frog (*Lithobates pipiens*) rangewide and historical occupancy: survey data and JAGS models

This deposit contains the two survey datasets and the two Bayesian occupancy model files used to estimate northern leopard frog (NLF, *Lithobates pipiens*) and American bullfrog (*Lithobates catesbeianus*) site occupancy across the western United States.

- **`HistoricalData_no location.csv`** — a targeted 2022–2024 field survey of historically occupied ("historical") and paired reference ("control") sites, combining environmental DNA (eDNA) water sampling with visual encounter surveys (VES).
- **`RangewideData_no location.csv`** — a compiled rangewide record of NLF/bullfrog presence–absence surveys (1985–2024) assembled from state agency, university, and published survey efforts.
- **`HistoricalOccupancyModel.txt`** and **`RangewideOccupancyModel.txt`** — the JAGS model specifications fit to those data.
- **`NLF_OccupancyModels.R`** — the R script that loads the data, fits both models, and produces the figures and summary tables.
- **`Metadata.xlsx`** — the machine-readable column dictionary this README is generated from (three sheets: `MetadataOverview`, `HistoricalData`, `RangewideData`).

---

## Files

| File | Type | Rows | Fields | Description |
|---|---|---|---|---|
| `HistoricalData_no location.csv` | CSV | 244 | 63 | Site-level eDNA + VES survey data, 2022–2024. Used by **both** the historical and the rangewide model. Location information censored. |
| `RangewideData_no location.csv` | CSV | 2,260 | 20 | Compiled rangewide presence–absence survey records, 1985–2024. Used by the rangewide model. Location information censored. |
| `HistoricalOccupancyModel.txt` | TXT | — | — | JAGS model code for the historical occupancy model. |
| `RangewideOccupancyModel.txt` | TXT | — | — | JAGS model code for the rangewide occupancy model. |
| `NLF_OccupancyModels.R` | R | — | — | Data preparation, JAGS model fitting, figures, and derived-quantity tables. |
| `Metadata.xlsx` | XLSX | — | — | Column dictionary for both CSVs plus a file-level overview. |

Both CSVs are comma-delimited, UTF-8, with a header row. In `RangewideData_no location.csv` the first (unnamed) column is an R row index carried over on export and can be ignored; `HistoricalData_no location.csv` has no such column. Missing values are coded `NA`.

> **Data sensitivity.** Northern leopard frog is a species of conservation concern and precise site locations are withheld. The `_no location` files are the redacted versions released here: site names and codes are retained as arbitrary identifiers so records can be linked across files, but coordinates are not distributed. Ecoregion, state, county, and elevation are retained as coarse spatial context. Requests for exact locations should be directed to the corresponding author and the contributing state agencies.

---

## Dataset 1 — `HistoricalData_no location.csv`

**Design.** 244 unique sites surveyed in 2022–2024 across 10 states (MT 52, NM 50, CO 40, ID 30, UT 29, WY 20, NV 12, AZ 5, WA 3, OR 3). Sites are classed as `historical` (n = 119; a documented past NLF record, last-record years spanning 1891–2023) or `control` (n = 125). Elevations range 469–3,278 m. Habitats are 141 lentic / 103 lotic, spanning streams, lakes, ponds, wetlands, earthen tanks, rivers, and reservoirs.

**Methods.** Each site received up to four eDNA water samples (`NLF_detect_edna_1..4`, `Bullfrog_detect_edna_1..4`) with recorded filtered volumes and per-sample PCR inhibition scores, and — at 236 of 244 sites — a timed visual encounter survey (`NLF_detect_VES`, `Bullfrog_detect_VES`) with survey duration and perimeter walked. Incidental VES detections of ten co-occurring amphibian species are also recorded.

**Detections.** NLF detected at 36 of 244 sites by any method (21 by eDNA); bullfrog detected at 41 sites by any method (38 by eDNA).

### Column dictionary

| Column | Type | Unit / coding | Definition |
|---|---|---|---|
| `Site.full.name` | Character | NA | Study site name |
| `NLF_detect_edna_1` | Integer | 1 = Detected, 0 = Undetected | eDNA Sample 1; Northern Leopard Frog detected presence indicator |
| `NLF_detect_edna_2` | Integer | 1 = Detected, 0 = Undetected | eDNA Sample 2; Northern Leopard Frog detected presence indicator |
| `NLF_detect_edna_3` | Integer | 1 = Detected, 0 = Undetected | eDNA Sample 3; Northern Leopard Frog detected presence indicator |
| `NLF_detect_edna_4` | Integer | 1 = Detected, 0 = Undetected | eDNA Sample 4; Northern Leopard Frog detected presence indicator |
| `NLF_detect_VES` | Integer | 1 = Detected, 0 = Undetected | Visual survey; Northern Leopard Frog detected presence indicator |
| `Bullfrog_detect_edna_1` | Integer | 1 = Detected, 0 = Undetected | eDNA Sample 1; Bullfrog detected presence indicator |
| `Bullfrog_detect_edna_2` | Integer | 1 = Detected, 0 = Undetected | eDNA Sample 2; Bullfrog detected presence indicator |
| `Bullfrog_detect_edna_3` | Integer | 1 = Detected, 0 = Undetected | eDNA Sample 3; Bullfrog detected presence indicator |
| `Bullfrog_detect_edna_4` | Integer | 1 = Detected, 0 = Undetected | eDNA Sample 4; Bullfrog detected presence indicator |
| `Bullfrog_detect_VES` | Integer | 1 = Detected, 0 = Undetected | Visual survey; Bullfrog detected presence indicator |
| `FieldFilter1_mL` | Numeric | mL | eDNA Sample 1; sample volume |
| `FieldFilter2_mL` | Numeric | mL | eDNA Sample 2; sample volume |
| `FieldFilter3_mL` | Numeric | mL | eDNA Sample 3; sample volume |
| `FieldFilter4_mL` | Numeric | mL | eDNA Sample 4; sample volume |
| `SurvMins` | Numeric | minutes | Visual survey; sampling time |
| `Perimeter_m` | Numeric | meters | Visual survey; sampling length walked |
| `Elev_m_EPQS` | Numeric | meters above sea level | Site elevation |
| `year` | Date | year | Sample year |
| `Inhibition_1` | Integer | factor 0–3, low → high inhibition | Sample inhibition score |
| `Inhibition_2` | Integer | factor 0–3, low → high inhibition | Sample inhibition score |
| `Inhibition_3` | Integer | factor 0–3, low → high inhibition | Sample inhibition score |
| `Inhibition_4` | Integer | factor 0–3, low → high inhibition | Sample inhibition score |
| `State` | Character | US state | Site US state |
| `Control_Historical` | Integer | 1 = historically occupied | Historical occupancy state of the site |
| `Year.of.Last.NLF.Record_New` | Date | year | Year last known occupied |
| `Surv_Date` | Date | M/D/Y | Date of survey |
| `Time.start` | Time | H:M | Time of survey start |
| `Time.end` | Time | H:M | Time of survey end |
| `Lentic_Lotic2` | Character | lentic, lotic | Site type of aquatic habitat |
| `Waterbody.type` | Character | — | Fine-scale site type |
| `VES_yn` | Integer | factor 0 or 1 | Indicator if a VES survey was conducted |
| `maxdepth_m` | Numeric | m | Whether max depth was above or below 1 m |
| `Dom_Substrate` | Character | — | Substrate type of dominant substrate |
| `AquaticVeg_Per` | Numeric | percent cover | Percent of perimeter with emergent aquatic vegetation |
| `Data.Source` | Character | — | Data source |
| `Ambystoma.macrodactylum_detect_VES` | Integer | 1 = Detected, 0 = Undetected | Binary detection indicator by species for VES method |
| `Ambystoma.mavortium_detect_VES` | Integer | 1 = Detected, 0 = Undetected | Binary detection indicator by species for VES method |
| `Anaxyrus.boreas_detect_VES` | Integer | 1 = Detected, 0 = Undetected | Binary detection indicator by species for VES method |
| `Rana.luteiventris_detect_VES` | Integer | 1 = Detected, 0 = Undetected | Binary detection indicator by species for VES method |
| `Spea.intermontana_detect_VES` | Integer | 1 = Detected, 0 = Undetected | Binary detection indicator by species for VES method |
| `Pseudacris.maculata_detect_VES` | Integer | 1 = Detected, 0 = Undetected | Binary detection indicator by species for VES method |
| `Anaxyrus.woodhousii_detect_VES` | Integer | 1 = Detected, 0 = Undetected | Binary detection indicator by species for VES method |
| `Lithobates.sylvaticus_detect_VES` | Integer | 1 = Detected, 0 = Undetected | Binary detection indicator by species for VES method |
| `Anaxyrus.cognatus_detect_VES` | Integer | 1 = Detected, 0 = Undetected | Binary detection indicator by species for VES method |
| `Lithobates.blairi_detect_VES` | Integer | 1 = Detected, 0 = Undetected | Binary detection indicator by species for VES method |
| `NLF_detect_any` | Integer | 1 = Detected, 0 = Undetected | Was northern leopard frog detected at a site, across all methods |
| `NLF_detect_eDNAany` | Integer | 1 = Detected, 0 = Undetected | Was northern leopard frog detected at a site, using eDNA |
| `Bullfrog_detect_any` | Integer | 1 = Detected, 0 = Undetected | Was bullfrog detected at a site, across all methods |
| `Bullfrog_detect_eDNAany` | Integer | 1 = Detected, 0 = Undetected | Was bullfrog detected at a site, using eDNA |
| `EcoregionL1` | Character | — | US EPA designated level 1 ecoregion |
| `EcoregionL2` | Character | — | US EPA designated level 2 ecoregion |
| `EcoregionL3` | Character | — | US EPA designated level 3 ecoregion |
| `SPI_Diff_Scaled` | Numeric | scaled | Standardized precipitation index; difference in SPI between current and historical regime |
| `SPI_Historical_Scale` | Numeric | scaled | Standardized precipitation index; historical regime |
| `SPI_Current_Scale` | Numeric | scaled | Standardized precipitation index; current regime |
| `LandUseChange_ToDeveloped` | Numeric | proportion [0,1] | Percent change to developed from baseline to 2023 |
| `LandUse2023_Developed` | Numeric | proportion [0,1] | Percent land use in developed classification in 2023 |
| `RACA_Invade` | Integer | 1 = Detected, 0 = Undetected | Has bullfrog been documented in the HUC-8 |
| `yslobs` | Numeric | years | Years since last northern leopard frog observation |
| `jday` | Date | Julian date | Julian date of visit |
| `jday.s` | Numeric | scaled | Scaled Julian date of visit |
| `Site.code` | Numeric | numeric factor | Alphanumeric site code |

---

## Dataset 2 — `RangewideData_no location.csv`

**Design.** 2,260 site records compiled from 15 independent survey efforts spanning 1985–2024 and 10 states (AZ 1,231; NM 291; CO 274; NV 120; WY 89; ID 88; UT 78; MT 62; WA 26; CA 1). Every row is a unique `SiteCode`. `nvisits` gives the number of visual encounter surveys behind each site record. Records fall in six EPA level-2 ecoregions: Upper Gila Mountains (1,224), Cold Deserts (346), Western Cordillera (342), South Central Semiarid Prairies (208), West-Central Semiarid Prairies (82), Warm Deserts (58).

**Contributing sources** (`Data.Source`, number of records):

| Source | Records |
|---|---|
| AZFG_AllNLFSurvs_2015-2025 | 1,091 |
| Piet Johnson Surveys 2007-2010 | 274 |
| Christman 2009 New Mexico Surveys | 260 |
| AZFG_RACHSurvs_1995-2019 | 122 |
| Nevada Hitchcock Thesis 2000 | 118 |
| Niall Clancy 2021-2024 Surveys | 89 |
| Idaho Lucid 2018Surveys HerpConBio2022 | 83 |
| Utah DWR Kevin Wheeler ANMI | 72 |
| Wyoming Fish & Game Wendy 2023 | 45 |
| Grand Canyon 2020 eDNA Surveys | 34 |
| Montana PPR Hossack 2015-2018 | 17 |
| Washington Erim Gomez 2010 | 16 |
| ClarksonRorabaugh_1989 Surveys | 14 |
| USGS ANMI 2024 Kenzi | 13 |
| Idaho Bullrog ARU Hossack 2021 | 12 |

Source identity is modelled explicitly as a random effect on detection, so `Data.Source` must be retained if the data are re-analysed.

**Detections.** NLF detected at 347 of 2,260 sites; bullfrog detected at 178 sites (4 records `NA` for bullfrog).

### Column dictionary

| Column | Type | Unit / coding | Definition |
|---|---|---|---|
| `SiteName` | Character | NA | Study site name |
| `NLF_detect` | Integer | 1 = Detected, 0 = Undetected | Was northern leopard frog detected at a site, across all methods |
| `Bullfrog_detect` | Integer | 1 = Detected, 0 = Undetected | Was bullfrog detected at a site, across all methods |
| `State` | Character | US state | Site US state |
| `County` | Character | US state's county | Site US state's county |
| `Surv_Date` | Date | M/D/Y | Date of survey |
| `Year` | Date | year | Sample year |
| `nvisits` | Numeric | surveys | Number of VES surveys conducted per site |
| `Data.Source` | Character | — | Data source |
| `RACA_Invade` | Integer | 1 = Detected, 0 = Undetected | Has bullfrog been documented in the HUC-8 |
| `Elev_m_EPQS` | Numeric | meters above sea level | Site elevation |
| `EcoregionL2` | Character | — | US EPA designated level 2 ecoregion |
| `SPI_Diff_Scaled` | Numeric | scaled | Standardized precipitation index; difference in SPI between current and historical regime |
| `SPI_Historical_Scale` | Numeric | scaled | Standardized precipitation index; historical regime |
| `SPI_Current_Scale` | Numeric | scaled | Standardized precipitation index; current regime |
| `LandUseChange_ToDeveloped` | Numeric | proportion [0,1] | Percent change to developed from baseline to 2023 |
| `LandUse2023_Developed` | Numeric | proportion [0,1] | Percent land use in developed classification in 2023 |
| `jday` | Date | Julian date | Julian date of visit |
| `jday.s` | Numeric | scaled | Scaled Julian date of visit |
| `SiteCode` | Numeric | numeric factor | Alphanumeric site code |

---

## Model files

Both files are JAGS (BUGS-language) model specifications, run with `rjags`/`jagsUI` from R. Neither file contains data, initial values, or MCMC settings — those are supplied by the calling R script. Both fit a **two-species conditional occupancy model**: bullfrog occupancy (`z_bf`) is estimated first and enters the NLF occupancy linear predictor as an interaction with HUC-8 bullfrog invasion status (`RACA`), so the effect of bullfrog presence on NLF occupancy is estimated free of bullfrog detection error. The two models use different priors, matched to how much repeated-detection information each dataset carries (see **Priors** below).

### `HistoricalOccupancyModel.txt`

Fit to `HistoricalData_no location.csv` alone. Asks whether historically occupied sites still hold NLF, and how that depends on time since the last record.

- **Occupancy (`psi`):** intercept `b0`, ecoregion effect `b1[reg]`, historical-vs-control contrast `b2`, a `years × historical` interaction `b3` (the decay in occupancy at historical sites with time since the last record), bullfrog-invasion effects `b4[1]*RACA` and `b4[2]*RACA*z_bf`, and a year random effect `b5[t]`. `years[i]` is given a `dnorm(0, 0.01)` prior so sites with unknown last-record years are imputed.
- **Bullfrog occupancy (`psi_bf`):** the parallel `f0`–`f5` parameter set.
- **Detection:** two processes per site. eDNA detection `p[i,k]` over `k = 1..nsamples` is a function of PCR inhibition and a quadratic in Julian date; VES detection `pves[i]` is a function of perimeter walked and a quadratic in Julian date, with an informed `dnorm(0, 1)` prior on the VES intercept `a0[2]`. `ef1`–`ef4` are effort/availability indicators that zero out unattempted samples.
- **Derived quantities:** Bayesian p-values `BP[1..4]` (NLF eDNA, NLF VES, bullfrog eDNA, bullfrog VES) from posterior-predictive replicates, and `predy[r,t]` — a 150-step projection of occupancy by ecoregion against time since the last record.

### `RangewideOccupancyModel.txt`

Fit jointly to **both** CSVs. The intensive eDNA + VES sites (`nsites`, covariates `Xcov`) come from `HistoricalData_no location.csv`; the compiled presence–absence records (`nsites2`, covariates `Xcov2`) come from `RangewideData_no location.csv`. Sharing the occupancy coefficients `b`, `b1`, `b4` — and the bullfrog analogues `f`, `f1` — across both blocks lets the rangewide records inform occupancy while the eDNA/VES block identifies the detection process.

- **Occupancy:** `inprod(Xcov[i,], b)` over the scaled environmental covariates (SPI terms, land-use terms, elevation), plus ecoregion `b1[reg]` and bullfrog-invasion terms `b4[1:2]`. There is no year random effect: each rangewide site was surveyed in a single year, so year-to-year variation cannot be separated from variation among sites, survey programmes, and ecoregions. (The year-effect lines remain in the model file, commented out.)
- **Detection, intensive block:** as in the historical model, with an added lentic/lotic effect (`a4`, `g4`) on eDNA detection. The VES intercepts `a0[2]` and `g0[2]` are shared with the compiled block.
- **Detection, compiled block:** VES only — a quadratic in Julian date plus a data-source random effect `er[datasource, 1:2]` (bullfrog and NLF), absorbing between-programme differences in survey protocol. Each record summarizes `Nv[i]` visual encounter surveys (`nvisits`; 1–96, median 1), so the probability of at least one detection is `1 - (1 - p)^Nv` and `p` is detection per survey. Because Julian date is not available for every compiled record, `jday2[i]` is given a `dnorm(0, 0.25)` prior (sd ≈ 2, roughly the shape of the observed data) and imputed.
- **Derived quantities:** Bayesian p-values `BP[1..6]` — NLF and bullfrog for each of the eDNA, intensive VES, and compiled VES data blocks.

### Variable-name crosswalk

| Model variable | Source column(s) |
|---|---|
| `y1[i,k]`, `bf1[i,k]` | `NLF_detect_edna_1..4`, `Bullfrog_detect_edna_1..4` |
| `y2[i]`, `bf2[i]` | `NLF_detect_VES`, `Bullfrog_detect_VES` |
| `y3[i]`, `bf3[i]` | `NLF_detect`, `Bullfrog_detect` (rangewide file) |
| `inhib[i,k]` | `Inhibition_1..4` |
| `perim[i]` | `Perimeter_m` |
| `jday[i]`, `jday2[i]` | `jday.s` |
| `hist[i]` | `Control_Historical` |
| `years[i]` | `yslobs` |
| `RACA[i]`, `RACA2[i]` | `RACA_Invade` |
| `lentic[i]` | `Lentic_Lotic2` |
| `reg[i]`, `reg2[i]` | `EcoregionL2` |
| `ryear[i]` | `year` (historical file; historical model only) |
| `Nv[i]` | `nvisits` (rangewide file) |
| `datasource[i]` | `Data.Source` (rangewide file) |
| `ef1`–`ef4` | Effort indicators derived from `FieldFilter1..4_mL` and `VES_yn` |
| `Xcov`, `Xcov2` | `SPI_*`, `LandUse*`, `Elev_m_EPQS` (scaled) |

---

## Running the analysis

`NLF_OccupancyModels.R` reproduces both model fits and the published figures and summary
tables. Place all deposited files in one directory, set that directory as the R working
directory, and source the script; every path in it is relative and no file outside the
deposit is read. It needs [JAGS](https://mcmc-jags.sourceforge.io/) installed, plus the R
packages `tidyverse`, `jagsUI`, `tidybayes`, `MCMCvis`, `reshape2`, `HDInterval` and
`cowplot`.

The script has six sections:

| Section | Contents |
|---|---|
| 1 | Libraries |
| 2 | Data loading and preparation |
| 3 | Historical model — fit, `MCMCsummary`, occupancy by historical/control status, covariate log-odds, second-stage regression on years-since-last-observation |
| 4 | Rangewide model — fit and `MCMCsummary` |
| 5 | Figures — covariate response curves, ecoregion and bullfrog-interaction panels, the years-since curve, and detection curves for day-of-year, perimeter searched and eDNA inhibition |
| 6 | Derived quantities — detection probabilities by method and species (6a), occupancy effect sizes as odds ratios and probabilities (6b), detection effect sizes including the day-of-year peak and the data-source random effect (6c) |

Sections build on each other and must be run in order: section 4 extends the data list
from section 3, and sections 5–6 use `mod1`, `mod2` and the objects created in section 2.
Each fit is saved with `saveRDS()` to `mod1.RData` / `mod2.rds` (read back with
`readRDS()`), and each figure to a `.png`, in the working directory. Section 6 prints to the console and writes nothing.

The script is the model-and-results subset of a larger working analysis. Alternative
fitting engines (NIMBLE, spOccupancy, INLA, ubms, sdmTMB), spatial model variants (CAR,
NNGP, spline, spatial thinning), the `unmarked` preliminary fits, the literature-derived
detection priors, the prior-sensitivity refits (Appendix S3), and the spatially thinned
comparison model have been removed. Two further omissions are worth naming because they
produced output in the original analysis: the raster prediction maps, which need a raster
stack not included here, and the naive day-of-year GLM exploration, which is not based on
either model. The retained code is otherwise unchanged.

Two consequences are worth noting for anyone comparing it against the archived CSVs:

- The CSVs are the post-processing analysis inputs, so record filtering and source
  reconciliation are already applied and are not repeated in the script. The derived
  fields `yslobs`, `jday`, and `jday.s` are likewise already present.
- The script selects some columns by position. Those indices are shifted by one relative
  to the original working code, because `HistoricalData_no location.csv` does not carry a
  leading row-index column. Each shifted line is flagged inline.

The script runs from top to bottom under R 4.5.2 with dplyr ≥ 1.1. Five post-hoc blocks
in the original working code did not run as written and were corrected in v1.1.0; none
affects either model fit:

| Location | Correction |
|---|---|
| Section 3, occupancy by historical status | `HDInterval::hdi()` split into named `LCI` / `UCI` columns (dplyr ≥ 1.1 rejects a two-value summary). |
| Section 3, `b4` half-eye plot | `b4` indexed as `b4[int]`. |
| Section 5, years-since figure | Rug layer given `psi = 0` so it no longer inherits a missing aesthetic. |
| Section 6a, NLF lentic detection | `a0 + a2` corrected to `a0 + a4` (the lentic term). |
| Section 6b, NLF occupancy by invasion status | `plogis(b0 + b1)` corrected to `plogis(b0)`, the reference ecoregion, matching Figure 3. |


### Priors

| | Historical model | Rangewide model |
|---|---|---|
| Regression coefficients | `dnorm(0, 0.1)` (SD 3.16) | `dnorm(0, 0.44)` (SD 1.5; Gelman et al. 2008) |
| VES detection intercepts `a0[2]`, `g0[2]` | `dnorm(0, 1)` | `dnorm(0, 0.44)` |
| Data-source SDs `sd.e[1:2]` | — | half-normal(0, 2.5), `dnorm(0, 0.16)T(0,)` (Gelman 2006) |
| Other random-effect SDs | `dunif(0, 10)` | — |

Occupancy and detection are separable only where a site contributes more than one
detection opportunity. In the historical data, 224 of 244 sites (92%) have at least two;
in the compiled rangewide records only 684 of 2,260 (30%) do. With few repeated
detection opportunities, diffuse priors leave room for a secondary posterior mode with
occupancy near 1 and low detection, so the rangewide model uses weakly informative
priors. The fitted posterior has no draws in that mode. The historical model is
insensitive to this choice (Appendix S3 of the associated publication).

MCMC settings for the published rangewide fit: 6 chains, 1,000 adaptation, 30,000
iterations, 15,000 burn-in, thin 5 (maximum R-hat 1.006 for occupancy and detection
parameters).

### Verification

Sections 1–2 and both JAGS data lists were run against the deposited CSVs (R 4.5.2) and
build without error. The dimensions the models expect:

| Quantity | Value |
|---|---|
| `nsites` / `nsamples` | 244 / 4 |
| `nsites2` | 2,260 |
| `nreg`, `nreg2` | 6 (Cold Deserts, South Central Semiarid Prairies, Upper Gila Mountains, Warm Deserts, West-Central Semiarid Prairies, Western Cordillera) |
| `ny` (historical model) | 3 |
| `nsources` | 15 |
| `Xcov` / `Xcov2` | 244 × 3 / 2,260 × 3 |
| `y1`, `bf1`, `ef1`, `ef3` | 244 × 4 |
| `y2`, `bf2`, `ef2`, `ef4` | length 244 |

Every positional selection resolves to the intended column (`y1` →
`NLF_detect_edna_1..4`, `bf2` → `Bullfrog_detect_VES`, `volume` → `FieldFilter1..4_mL`,
`perim` → `Perimeter_m`), the historical/control contrast codes control = 0 and
historical = 1, and the occupancy initial values recover 36 NLF and 41 bullfrog detected
sites, matching `NLF_detect_any` and `Bullfrog_detect_any`. Re-deriving `jday.s` from the
archived `jday` reproduces the stored values to within 5 × 10⁻¹⁰.

Two harmless behaviours to expect when running it. `Bullfrog_detect_edna_4` is entirely
`NA` — no site had a fourth bullfrog eDNA sample scored — so it is read as a logical
column and coerced to `NA` doubles in the data matrix. And `max(..., na.rm = TRUE)` over
the 19 rows with no eDNA sample (23 for bullfrog) emits `-Inf` warnings that the
following line converts to `NA`, as intended. Both models also receive a few data
objects their model file does not reference, which JAGS reports as unused variables.

`Nv` holds one entry per rangewide record (2,260; 6,451 surveys in total, 1,576 records
from a single survey) and has no missing values.

## Version history

- **v1.1.0** — Corrected rangewide model. Detection for each compiled record now uses all
  `nvisits` surveys behind it (`1 - (1 - p)^Nv`); v1.0.0 treated each record as a single
  survey. The year random effect was removed, because its index for the compiled records
  was misaligned with the records and each rangewide site was surveyed in a single year.
  Rangewide priors changed to those in **Priors** above. Added `NLF_OccupancyModels.R`,
  this README, and `Metadata.xlsx`. The coordinate columns (`Start_Lat`, `Start_Lon`) and
  an unnamed row-index column were removed from `HistoricalData_no location.csv`, and the
  free-text `Comments` column, which included survey coordinates and directions in some
  records, was removed from `RangewideData_no location.csv`. Neither column is used by the
  models; all other data values and the historical model are unchanged.
- **v1.0.0** — Initial release: the two CSVs and the two JAGS model files.

## Reuse notes

- Continuous covariates ending in `_Scale`, `_Scaled`, or `.s` are already centred and scaled; the raw values are not distributed here. Refitting on a subset of records requires rescaling.
- `NA` is meaningful and is not interchangeable with `0`: it marks a sample or survey that was not attempted, or a record whose value is unknown. The models handle these through the `ef1`–`ef4` effort indicators and through priors on imputed quantities (`years[i]`, `jday2[i]`).
- The two datasets are not independent. `HistoricalData_no location.csv` supplies the intensive data block of the rangewide model, so results from the two model files should not be treated as independent replicates.
- Site identifiers are arbitrary and carry no spatial meaning; they exist only to link records within this deposit.

## License and citation

- **License:** CC BY 4.0
- **Cite this dataset as:** Gould, P. R. 2026. *Northern leopard frog rangewide and historical occupancy: survey data and JAGS models*. Version 1.1.0. Zenodo. https://doi.org/10.5281/zenodo.17955529
- **Associated publication:** Hossack, B. R., P. R. Gould, K. M. Stemp, B. J. Tornabene, B. L. Christman, N. G. Clancy, W. Estes-Zumpf, C. S. Goldberg, E. Gómez, B. Holton, P. T. J. Johnson, M. Lucid, A. K. Owens, J. C. Rorabaugh, B. H. Sigafus, K. K. Wheeler, and E. Muths. In press. Multi-decadal changes in occurrence of an iconic amphibian linked with regional drought and invasive bullfrogs. Ecosphere.
- **Contact:** Philip R. Gould, pgould@usgs.gov
- **Funding:** Financial support was provided by State Wildlife Grants (Arizona, Wyoming, Utah); Arizona Heritage Fund; Utah Species Protection Account (Utah Division of Wildlife Resources); New Mexico Department of Game and Fish; Wyoming Game and Fish Department; Bureau of Land Management; U.S. Forest Service; Clark County (Nevada) Desert Conservation Program; U.S. Fish and Wildlife Service; Morris Animal Foundation; City of Boulder Open Space and Mountain Parks; Colorado Division of Wildlife; Colorado Wildlife Conservation Grant Program; Strategic Environmental Research and Development Program (SERDP; Grant W74RDV40686655); and U.S. Geological Survey (USGS) Amphibian Research and Monitoring Initiative (ARMI).
- **Acknowledgements:** Survey records were contributed by Arizona Game and Fish Department, Utah Division of Wildlife Resources, Wyoming Game and Fish Department, the U.S. Geological Survey, and the individual investigators named in `Data.Source`.
