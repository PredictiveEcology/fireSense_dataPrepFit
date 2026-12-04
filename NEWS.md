# fireSense_dataPrepFit 1.3.0.9011 (development version)

* `fireSense_ignitionFit`'s `doFit` may now differ from this module's, so a run can refit one model and read the other's fit (e.g. spread `FALSE`, ignition `NA`). With `skipUnusedFitPrep` (the default) init stopped when they differed; `doFit` is now checked only against `fireSense_spreadFit`'s, the other spread module.
* The SpreadFit ledger is read with `fireSenseUtils::readFitLedger()`: with `doFit` FALSE and a `spreadFitFilename` that is missing or has no rows, the newest production fits (`"latest"`) are read, so a run that only reads a fit needs no ledger of its own. `doFit` is resolved with `fireSenseUtils::moduleDoFit()` (the deprecated aliases count) where the module reads it. Needs fireSenseUtils >= 0.2.3.9202.
* `ageDisturbanceSources = "all"` changes with LandR's rule (Pre-CanLaD or NFDB before 1972; Pre-CanLaD 1972-1984; CanLaD or NTEMS, or NFDB and NBAC agreeing, from 1985), for the per-year stand ages and `disturbancePixelsByYear`, through `LandR::prepInputsDisturbanceYear()`. The parameter also takes record names (any of `"NFDB"`, `"NBAC"`, `"CanLaD"`, `"NTEMS"`, `"PreCanLaD"`). The default `"NFDB"` is unchanged. Needs LandR >= 1.2.0.9069.
* Biomass_borealDataPrep now gets the stand age map and land cover of its own `dataYear` from `dataPrepBuild` (`vegStartYearName()`), not those of the last of `dataYears`. A run whose vegetation starts before the last data year (the attribution hindcasts, `dataYear` 1985) got the 2020 stand ages on 1985 biomass and species: stands burned in 1980-1985 started at about 38 years, and stands that burn in 1986-2020 at about 11. Fits, hindcast validation and NRV runs are unchanged: they read the per-year lists, or start from the last data year.
* The per-year stand age maps (`standAgeMaps`, which the fits' vegetation and the hindcasts use) reset age at the last stand-replacing disturbance from `LandR::prepInputsDisturbanceYear()` (NFDB, NBAC and CanLaD fire and harvest) with the new parameter `ageDisturbanceSources = "all"` (opt in; same parameter as Biomass_borealDataPrep's, checked to match, so set it in `.globals`), so they match the simulation's own starting ages; `youngAge` then follows the same fires and cuts (new `disturbancePixelsByYear`). It is this module's own parameter because a hindcast runs without Biomass_borealDataPrep. With `"NFDB"` (the default) nothing changes. Opting in changes the vegetation the fits are made with.

* New parameter `saveFitTables` (default `character(0)`: nothing is written). `"ignition"` and/or `"escape"` write `fireSense_ignitionCovariates` and `fireSense_escapeCovariates`, the exact tables the fits are trained on, to `outputPath(sim)` as `<table>_<ELF>.qs2` (qs2) and list them in `outputs(sim)`, so an analysis outside the fit can use them. They are written by a new event `saveFitTables` after the prep events: it is never cached (`.neverCache`) and reads the tables from the simList, so a cached `prepIgnitionFitData` still writes them. No table changes, and the parameter is not in the cache keys (`cacheKey = FALSE`).

* New parameter `spreadClimateCurve` (`FALSE` by default: nothing changes). `TRUE` adds a covariate `<C>_curve = softplus(C - k, s)` (smooth, no corner) for each spread climate variable `C`, with its own coefficient, so the climate response can steepen in dry years; `k` and `s` are the ELF's median and sd of `C` over the burnable pixels of all the fit years. They are in `sim$climateCurvePars`, which `fireSense_spreadFit` writes to the ledger row, and `fireSense_spreadPredict` builds the term from them. A negative coefficient flattens the dry side. A reused ledger fit keeps its own curve terms and their `k` and `s`. The code is `fireSenseUtils::climateCurvePars()`, `addClimateCurve()`, `softplus()` and `climateTermCols()`, in the `prepSpreadFitData` cache key. Needs `fireSense_spreadFit`, `fireSense_spreadPredict` and fireSenseUtils with the curve (fireSenseUtils >= 0.2.3.9196).

* No prescribed burn is fitted: the spread fit's fire polygons and the ignition fit's NFDB points are selected by `fireSenseUtils::modelledFires()` (the causes of `fireCauses`, and no NBAC `PRESCRIBED`, NFDB `PRESCRIBED`, `FIRE_TYPE` or `H-PB` fire). It replaces the module's `polysOfCauses()`. Needs fireSenseUtils with `modelledFires()`; spread and ignition fits made before this included the prescribed fires of the wanted causes.

* `spreadCovariates` takes two more values, `"climate"` (the intercept and the spread climate variable(s) only) and `"fuel"` (the intercept, `youngAge`, fuel and non-forest classes), beside `"all"` (default) and `"none"`, for an ANOVA of what drives spread-fit quality. The covariate tables are still made. `spreadInteractions = "climate:fuel"` stops with `"fuel"` and `"climate"` (it needs both). The default is unchanged.
* `coreFractionByYear()` and `addCoreFraction()` moved to fireSenseUtils (exported there, with their tests), so `fireSense_dataPrepPredict` gives the covariates it predicts the same `coreFraction`; this module calls `fireSenseUtils::addCoreFraction()`, with the same results. `prepIgnitionFitData` keys on `addCoreFraction()`, `coreFractionByYear()` and `inELFCore()`, so its cached result is recomputed once. Needs fireSenseUtils (>= 0.2.3.9183).
* `fitFileSuffix` is removed: an experiment names its ledger file in full (`spreadFitFilename`). With `"latest"`, the SpreadFit ledger is read with the run's escape definition (`fireSenseUtils::readSpreadFitLedger(escapeDefinition =)`), so a stored fit made under another, or with another fuel scale, is not used. Needs fireSenseUtils >= 0.2.3.9179.
* New parameter `.plots` (default `"screen"`) for the historical fire maps of the fit data. It was used (`anyPlotting(Par$.plots)`) but not declared, so it was `NULL` (no plots) unless `.globals` set it. `NA` or `NULL` for none.
* With `skipUnusedFitPrep = TRUE`, `prepIgnitionFitData` and `prepEscapeFitData` (the lightning download and ignition covariates, ~14 min in one run) are now left out when `fireSense_ignitionFit`'s own `doFit` is FALSE, as the spread covariates already are; `prepSpreadFitFireData` goes with them. Run when its `doFit` is TRUE or NA. `ignitionFirePoints` and `nonEscapedFireSizesHa` are still made at init. `skipUnusedFitPrep` is now TRUE by default: a run that does not fit prepares no fit data. Set it FALSE (for both this module and `fireSense_spreadFit`, e.g. `.globals = list(skipUnusedFitPrep = FALSE)`) to prepare everything, as before.

* The "Historical Fire Maps" figure is now listed in `outputs(sim)` on every run. Its outer `Cache()` skipped `Plots()` on a hit, so the figure was missing from the run's saved files; `Plots(useCache = TRUE, .cacheExtra = )` (SpaDES.core, PredictiveEcology/SpaDES.core#535) now skips building the maps on a hit and still records the figure.

* New parameter `spreadInteractions` (default `character(0)`: nothing changes, the formula string is byte-identical). `"climate:fuel"` adds to the spread formula one interaction term for each spread climate variable and each fuel covariate (`fireSenseUtils::spreadFuelCols()`: not `youngAge`, `nfLCC_*` or `treedWetland`), e.g. `CMD:dom_agb_Pice_mar`, after the main effects, so `fireSense_spreadFit` fits fuel x climate interactions with the other terms (`spreadRHS()`, `checkSpreadInteractions()`). Each term is the product of its two covariates after each is rescaled and centred, 0 where `youngAge` cleared the fuel, in the fit and in `fireSense_spreadPredict`; each main effect is then the slope at the mean of the other covariate, so the drought >= 0 and fuel >= 0 bounds apply at typical conditions (`fireSenseUtils::spreadProbFromIntegerCovs()`). It needs `spreadCovariates = "all"`. Needs fireSenseUtils >= 0.2.3.9177 (#242), and `fireSense_spreadFit` and `fireSense_spreadPredict` with their interaction PRs. Adding `spreadFuelCols` to `prepSpreadFitData`'s `.cacheExtra` re-runs that event once.
* New parameter `spreadClimateSplit` (default `FALSE`: nothing changes, the formula string is byte-identical). `TRUE` splits the spread climate variable `C` into two terms with a coefficient each: `C_yr`, the year's median of `C` over the ELF's burnable pixels (one value for every pixel of a year: the year-to-year swings), and `C_dev`, `C` minus it (the departure from the year's median: the gradient within a year). The median is over the burnable pixels, not the fire buffers, so `fireSense_spreadPredict` can make the same value from a year's climate layer; both use `fireSenseUtils::splitSpreadClimate()`. `annualSpreadCovariates()` has a new argument `climateSplit`. The parameter is in the `prepSpreadFitData` cache key, so that event re-runs once. Needs `fireSenseUtils::splitSpreadClimate()` (Depends-on PredictiveEcology/fireSenseUtils); the `reqdPkgs` floor is set after that merges. Run it with `fireSense_spreadFit` and `fireSense_spreadPredict` of the same change; a prediction needs no setting, it reads the terms from the ledger row. A ledger fit that is reused (`doFit` FALSE) keeps its own split: `Init()` takes it from the row's coefficient names (`mod$spreadClimateSplit`, `useClimateSplit()`), so a predict-only job with the parameter `FALSE` still gets `CMD_yr`/`CMD_dev`. The reference pixels are chosen by `fireSenseUtils::climateSplitRefPixels()`.

* `spreadInteractions = "climate:fuel"` now works with `spreadClimateSplit` (the two together stopped in `checkSpreadInteractions()`). With the split on, each interaction is built from the between-year term, `CMD_yr:fuel` (the year's ELF median of CMD times the fuel), and the within-year `CMD_dev` does not interact. `checkSpreadInteractions()` lost its `climateSplit` argument; `spreadRHS()` builds the term names from `fireSenseUtils::climateSplitYrSuffix`. Without the split nothing changes. Run it with `fireSense_spreadFit` and `fireSense_spreadPredict` of the same change.

* New parameter `seedVegInit` (default `1`; `NA` = no seed, the old behaviour). The nested `Biomass_borealDataPrep` runs that rebuild `cohortDatas` and `pixelGroupMaps` draw random numbers (age and biomass models fit to a random subset, replacement land cover), so the same ELF got different vegetation on different machines. `seedVegInit` is passed as the nested module's `.seed` for `init`, so the vegetation is the same everywhere for a given seed and different for another one. The seed is in the cache key of the nested run, which re-runs once under the default. Needs `Biomass_borealDataPrep` with the seed in the keys of its inner `Cache()` calls (`Depends-on` there).

* `allFirePixelsByYear()` is one call of `fireSenseUtils::firePixelsByYear(fireRaster =, firePolys =, template =)`, which now also checks the raster's geometry, and `stopIfNonForestCannotBeYoung()` is `fireSenseUtils::stopIfNonForestCannotBeYoung()`, which `fireSense_dataPrepPredict` calls too. `addAnnualYoungAge()` builds its time-since-disturbance table with `fireSenseUtils::tsdTable()`. No change in results. Needs fireSenseUtils >= 0.2.3.9177 (#239).

* New parameter `spreadCovariates` (default `"all"`: nothing changes, the formula string is byte-identical). `"none"` gives the spread formula `~ 1`, the null model: an intercept and no covariate, the baseline that a fit with covariates has to beat. It needs `spreadIntercept = TRUE` (`Init()` stops otherwise). The covariate tables are still made, so every downstream input is present. Fit it with `fireSense_spreadFit` and fireSenseUtils with `spreadHasCovariates()`; a hindcast of the fit sets `spreadCovariates = "none"` too (`.globals`).
* New parameter `skipUnusedFitPrep` (default FALSE: nothing changes). TRUE, in a job that cannot fit, validate, profile or hold out a fold (`fireSenseUtils::fitDataNeeded()`: `doFit` FALSE, no `heldOutFold`, `fireSense_spreadFit`'s `mode` without "validate" or "profile"), leaves out the spread covariates, the slowest step: about 2.5 minutes of every hindcast year-job. The spread fire data (new event `prepSpreadFitFireData`, the fire half of `prepSpreadFitData`) and `prepIgnitionFitData` and `prepEscapeFitData` still run, so `spreadFirePolys`, `escapeFireSet`, `ignitionFirePoints` and the escape covariates are what a full run makes. The same parameter of `fireSense_spreadFit` (`.globals = list(skipUnusedFitPrep = TRUE)`); init stops if they differ on it or on `doFit`. Not in the cache keys. Needs fireSenseUtils >= 0.2.3.9167 (the version assumed for the PR that adds `fitDataNeeded()`).

* `fireSense_ignitionCovariates` has a new column `coreFraction`: the share of each coarse pixel's flammable cells that are in the core of `rasterToMatchLargeELF` (1 in the core, 0 in the buffer, fractional at the edge; computed per data year from `flammableRTMs`, with `fireSenseUtils::inELFCore()` and the aggregation of the coarse covariates). The ignitions are counted in the core only, so fireSense_ignitionFit weights each pixel by it; without it the fit spread the core's ignitions over core and buffer and hindcasts simulated about 0.8 of the observed ignitions. It is an exposure, not a covariate (`fireSenseUtils::coreFractionTxt`, fireSenseUtils >= 0.2.3.9161), and the escape formula leaves it out. The `prepIgnitionFitData` event re-runs once (its code changed). Used with PredictiveEcology/fireSense_ignitionFit (`Depends-on` there).
* New parameter `spreadClimateCandidates` (default: the default ignition variables plus `Tmax_sm` and `PPT_sm`): `climateVariablesForFire$spread = "auto"` now chooses among it, not among `climateVariablesForFire$ignition`, which IgnitionFit still uses whole and unchanged. The candidates' layers are prepared with `climateVariables`, but only the chosen variable enters the spread tables. Precipitation is scored as decreasing with dryness. The default `auto` choice can now be `Tmax_sm` or `PPT_sm`, so spread fits and results can change; they need `Tmaxsm` and `PPTsm` in `fireSenseUtils::climateCovRanges` (PredictiveEcology/fireSenseUtils, branch `climate-ranges-summer`). It is a module parameter, so changing it re-runs the cached events.

* Every output now says which events write it (`createsOutput(events = )`, SpaDES.core PR #524): a cached event restores only the outputs declared for its event type, so a cache hit of `prepIgnitionFitData` no longer puts an old `fireBufferedListDT` (made by `prepSpreadFitData`) back, nor do the other events restore objects they never make. The events were traced from the code (`test-outputEvents.R` checks them against it). Older SpaDES.core ignores `events`. The cache keys of this module's events change once (the output metadata is in them), so each re-runs once.
* The core-start fit uses fireSenseUtils' shared functions (PredictiveEcology/fireSenseUtils#222) instead of its own copies: `inELFCore()` (core pixels; a multi-ELF categorical `rasterToMatchLargeELF` now counts), `escapeDefinitionOf()`, `dataYearElement()` and `polySizeColTxt`. Points follow their size-filtered polygons rather than being filtered by size a second time; `withIDsIn()` takes a vector of IDs. Removed: `corePixelIDs()`, `escapeDefinitionOf(Par)`, `fireSizeColumn()`, `flammableRTMName()`. Needs fireSenseUtils with PredictiveEcology/fireSenseUtils#222.
* The spread fit, and the ignition and escape fits, now use the fires and ignitions of the ELF's core only (`rasterToMatchLargeELF == 2`; the buffer only removes edge effects). A fire is in the ELF if its start, the polygon centroid moved to the nearest burnable pixel (`harmonizeFireData()`, never the NFDB point), is in the core: `fireSenseUtils::escapeFireSet()` gives the starts, and only core-start fires stay in `spreadFirePoints` and `fireBufferedListDT`. Buffer-start fires are not fitted. `spreadFirePolys` keeps every escape polygon, and the new output `escapeFireSet` holds their starts with `core`. `prepare_IgnitionFit()` makes `ignitionFirePoints` the core's NFDB points with `fireSenseUtils::escapeIgnitionPoints()` (a core-start escape that no point matches adds one at its start; the points of buffer-start escapes are left out) and `prepare_EscapeFit()` counts its `escaped` points; this replaces `polygonIgnitions()` and `escapedIgnitions()`. Without `rasterToMatchLargeELF` (new optional input) every fire is core. New output `fireSense_spreadFitCorePixels`, the `pixelID`s of the core. `escapeSizeHa` is checked with `paramCheckOtherMods()` like `fireCauses`, and `fireSenseUtils::escapeFireSetDeps()` is in the cache key of the three prep events, which re-run once. Refit with a new `fitFileSuffix`. Used with PredictiveEcology/fireSenseUtils#221.
* Summer maximum temperature (`Tmax_sm`, ClimateNA's mean of the monthly `Tmax06`-`Tmax08`) can be requested in `climateVariablesForFire` (as `spread`, or as an ignition covariate): climateData serves it as it does `CMD_sm`. It is not in the defaults or the `"auto"` choice. `fireSense_spreadFit` also needs a fixed range for `Tmaxsm` (`fireSenseUtils::climateCovRanges`) before it can be fitted.

* New parameter `wholeLandscapeSpreadCovariates` (default `FALSE`: nothing changes). When `TRUE`, `fireSense_annualSpreadFitCovariates` and `fireSense_nonAnnualSpreadFitCovariates` have every flammable pixel of the ELF, not only the fire buffers, with the same names and columns, and the buffer tables are not made. They let a spread fit re-simulate fires cut at a buffer edge at their true size. `fireBufferedListDT` and the fire objects are unchanged. Both versions of the tables come from the same functions (`annualSpreadCovariates()`, `nonAnnualSpreadCovariates()`), called with the buffer pixels or every burnable pixel. Costs minutes and 0.5-1.5 GB per ELF in the event cache. The new parameter is in the `prepSpreadFitData` cache key, so that event re-runs once after this change.

* `readSpreadFitLedger()`, the climate-variable helpers (`defaultClimateVariablesForFire`, `climateNAnames()`, `fireClimateLayers()`, `addFitClimateVariables()`, `canClimateProjectedYears()`), `nfdbFirePoints()`, `pointsOfCauses()`, `dropRepeatedFirePoints()` and `nonEscapedFireSizes()` moved to fireSenseUtils, with their tests, so `fireSense_dataPrepPredict` and `fireSense_burn` can do the same in a run without this module. `Init()` uses `fireSenseUtils::addFitClimateVariablesForFire()`, and `ignitionFirePoints` comes from `fireSenseUtils::nfdbFirePointsOfCauses()`.
* Over several ELFs (`.ELFind` of a `studyAreaLarge`), `Init()` needs a stored fit for each, and takes the species and fuel objects from all their ledger rows (it took the first ELF's only).

* `doFit` defaults to FALSE (was NA), as in `fireSense_spreadFit` and `fireSense_ignitionFit`: a run never fits unless asked. With no SpreadFit ledger row for the ELF (under `fitFileSuffix`), `Init()` stops before any data preparation, with an error naming the ELF and the ledger suffix and saying how to fit (`doFit = NA` or `TRUE`). A user who adds fireSense to a project only to predict can no longer start a fit by accident. A held-out fold (`heldOutFold` 1 or 2) does not stop.

* `Init()` builds the per-ELF species, land-cover and climate inputs of the SpreadFit ledger rows with `fireSenseUtils::spreadFitLedgerInputs()` and `spreadFitLedgerInputLists()`, the same functions `fireSense_spreadFit` uses to rebuild them after it writes its row. The objects it sets are unchanged; the module's `ledgerColumns()` moved into that function.

* `fireCauses` now defaults to `fireSenseUtils::fireSenseFireCauses` (`c("natural", "unknown")`) and drives the ignition points, the polygon ignitions and escapes, and the spread-fit polygons together. Before, the default `NULL` used natural fires for ignitions and escapes but every cause for the spread fit, so the spread model was fitted to more fires than the escape model and the observed record counted (hindcast escapes were 0.6-0.75 of the fit's). `NULL` is no longer a value. `Init` checks `fireCauses` against the other modules with `SpaDES.core::paramCheckOtherMods()` and errors if they differ. Default fits change: refit with a new `fitFileSuffix`.

* New parameter `fireCauses` (default `NULL`: nothing changes). It sets the fire causes of all three models together, by cause groups (`"natural"`, `"unknown"`, `"human"`, `"other"`): the ignition points (NFDB `CAUSE`; was hard-coded L, N), the polygons that add an ignition and an escape (`fireSenseUtils::polygonIgnitions(naturalPolyCauses =)`, NBAC `FIRECAUS`), and the polygons the spread model is fitted to (every cause by default; `spreadFirePoints` follow). `fireSenseUtils::fireCauseCodes()` is the one table mapping groups to values, shared with the hindcast (NFDB `U`, NBAC `Undetermined` are unknown; a missing cause too). `c("natural", "unknown")` counts both in all three. With it set, escapes are matched to the selected polygons only. Fits change: use a new `fitFileSuffix`; the ledger's reuse is spatial, not by parameter. Needs fireSenseUtils with `fireCauseCodes()` (Depends-on: PredictiveEcology/fireSenseUtils#193; the floor goes in after that merges and is bumped).

* The spread-fit climate table reads only the fire-buffer pixels of each year from the climate rasters, not every cell of every fire-year layer, which cut a large memory peak in phase 1 (ELF 12.1_2: about 13 million cells, 39 fire years; the step took the process from 20 to 34 GB). The fit data are identical. Floor `fireSenseUtils` 0.2.3.9130 (`climateRasterToDataTable()` reading by `Index`, PredictiveEcology/fireSenseUtils#192; the floor needs the bump after that PR merges).

* Each spread-fit fire's target size is now its burned area on burnable pixels, not its polygon area. The fit's landscape has burnable pixels only (`landcoverDTs`), so a polygon's non-burnable part was a size no simulated fire could reach: on ELF 10.3.1_2 the median fit fire was 6% burnable (2012: a 7,516 ha polygon with 397 ha burnable). `spreadFirePoints` gains column `fireSenseUtils::burnableHaTxt` (`BURNABLE_HA`; `POLY_HA` is kept), which `fireSense_spreadFit` uses. New parameter `minBurnableFireSizeHa`: fires with less burnable area leave `fireBufferedListDT` (the spread fit's fires), with a message counting them; they stay in `spreadFirePoints` and `spreadFirePolys`, so the escape data, which define an escape by polygon area, are unchanged. Its default, `NA`, is `escapeSizeHa`, the smallest fire the spread objective scores. Spread fits change: refit with a new `fitFileSuffix`. Floor `fireSenseUtils` 0.2.3.9128.

* The default `ignitionFirePoints` drops NFDB rows that repeat another row's date and location exactly, keeping the largest (`dropRepeatedFirePoints()`). These rows nearly always carry a different `FIRE_ID` and were counted as separate ignitions: 554 of the 134,007 natural fires of 1986-2025 in NFDB release 20260811, 319 of them in BC. Ignition and escape counts, and so the ignition fits, change slightly where they occur.

* Fixed: `prepare_SpreadFitFire_Vector()` dropped every fire polygon of a year whose post-harmonization points were not in the polygons' order. `poly[[IDvar]] %in% point[[IDvar]]` compared two data.frames, one `TRUE`/`FALSE` for the whole year, and `harmonizeFireData()` reorders points. Since escapes are counted from these polygons (#82), the escape fit lost those years' escapes (ELF 6.6.1: 64 of 127 polygons in 9 years; the escape fit saw 26 escapes instead of 57, and hindcast escapes fell to 0.41 of observed). New internal `withIDsIn()` compares ID values; the same pattern in the ID-coercion step uses it too. Escape (and ignition) fits change: refit with a new ledger suffix. The spread fit does not read `spreadFirePolys` and is unchanged.

- An escape is now an ignition that became a fire polygon of at least `escapeSizeHa`, the fires the spread model is fitted to, not an NFDB point whose reported `SIZE_HA` reached it (Eliot, 2026-10-25). `prepEscapeFitData` marks escapes with `fireSenseUtils::escapedIgnitions()` on `ignitionFirePoints` and `spreadFirePolys` (a point in or within 1 km of a polygon; one escape per polygon), and stops if there are no fire polygons. A natural-cause polygon that no natural ignition point matches is now an ignition too, and escapes: `prepIgnitionFitData` adds it to `ignitionFirePoints` (`fireSenseUtils::polygonIgnitions()`) at the start point the spread fit gives the fire (`spreadFirePoints`: the polygon centroid moved to the nearest burnable pixel of the fire by `harmonizeFireData()`). So `prepSpreadFitData` now runs before `prepIgnitionFitData` and `prepEscapeFitData`; it sets the fire years itself (new `fitYearNames()`), which also lets it run when only `fireSense_spreadFit` is prepared. Without spread preparation the start points are the raw polygon centroids. The hindcast's observed ignitions and escapes (`fireSense_summary`) read the augmented `ignitionFirePoints`. The cache keys of `prepIgnitionFitData` and `prepEscapeFitData` now include the bodies of `polygonIgnitions()`, `ignitionPolygonPairs()`, `escapedIgnitions()` and `escapedFires()`; `prepSpreadFitData`'s key changes once (the fire years are no longer set before it). Needs fireSenseUtils with these functions (Depends-on: PredictiveEcology/fireSenseUtils#187). Ignition and escape fits change: refit with a new `fitFileSuffix`.

- Fixed: the spread formula took the climate variables of every ELF in the ledger, not just this ELF's. ELF 6.2.2 (fitted with CMD) was refitted with CMD and CMDsm, its neighbours' variable, two near-collinear terms; `spread = "auto"` never chose. Rows 6.4, 6.5, 6.6.2 and 11.1_2 of the production ledger were saved with two terms this way. The formula now has this ELF's own variable: its ledger fit's when that fit is reused, otherwise the requested one (`"auto"` chooses afresh). `climateVariablesForFire$spread` still lists every ELF's, for prediction. New parameter `doFit`, the same as `fireSense_spreadFit`'s: with `TRUE` (refit) the ledger row's variable is not reused. Fits of ELFs with neighbours on another variable change.

- The ignition covariate cache key (`ignitionCovariatesCreate`) also includes the body of `fireSenseUtils::fuelCovsToCoarse()`, the new function `prepare_FuelCovsCoarseByYear()` aggregates with, which keeps a coarse cell with a non-flammable pixel in the fit instead of dropping it with its ignitions (20% of the core's natural ignitions on ELFs 6.6.1 and 6.6.2). Floor `fireSenseUtils` raised to 0.2.3.9111 (Depends-on: PredictiveEcology/fireSenseUtils#172). The key changes once; fits must be redone.

- New parameter `fitFileSuffix` (default `""`), the same in `fireSense_spreadFit`, `fireSense_ignitionFit` and `fireSense_ELFs` (checked with `paramCheckOtherMods()`): with `spreadFitFilename = "latest"`, the SpreadFit ledger is read from the files with that suffix only (`fireSenseUtils::latestSpreadFits(suffix =)`), so a test run never reads the production fits. `""` is unchanged. Needs fireSenseUtils (>= 0.2.3.9104).
- R CMD check of the module's package form has no notes: `NEWS.md` had two "(development version)" headings and none with a version, so it could not be parsed (one heading now, with the version), undefined names are declared (`R/globals.R`), and `methods`, `stats` and `utils` are in `reqdPkgs` for `is()`, `setNames()`, `var()`, `getFromNamespace()` and `modifyList()`. No change to results. One check warning remains: `SpaDES.core::convertToPackage()` writes `import()` for every `reqdPkgs` entry, so the whole-package imports clash ("replacing previous import").

- Fixed: `.inputObjects` (1-2 h of data preparation per ELF) was redone whenever the SpreadFit ledger changed, e.g. when any ELF's fit landed, because `spreadFitPreRun` was declared as an input and `fireSense_ELFs` puts the whole ledger in the simList before `.inputObjects` runs. It is now an output only. `.inputObjects` never reads it; `Init()` always assigns it (this study area's rows from `CacheGeo`, or `NULL`), and `dataPrepBuild`, `prepIgnitionFitData`, `prepEscapeFitData` and `prepSpreadFitData` key on it through `.useCacheArgs`, so a new fit of this study area still re-runs them and a cached event cannot restore an old row. Results are unchanged; the `.inputObjects` key changes once.

- The strictly-before rule (a fire year uses the latest data year before it) is `fireSenseUtils::dataYearBefore()` and `dataYearElement(before = TRUE)`, shared with the spread objective, which read the tables by "not after" and failed in its first DEoptim generation for fire years equal to a data year; this module's own `vegetationYear()` is gone. Results are unchanged. Floor `fireSenseUtils` raised to 0.2.3.9100 (Depends-on: PredictiveEcology/fireSenseUtils#159).
- The `fireYears` default is plain `fireSenseUtils::defaultFireYears()`, which now starts in 1986 (before, this module dropped its first year with `[-1L]`). Floor `fireSenseUtils` raised to 0.2.3.9099, the first version whose `defaultFireYears()` starts in 1986 (PredictiveEcology/fireSenseUtils#158). The default fire years do not change; `fireSense_ELFs` shares them.

- Fixed: each fire year is fitted against vegetation from an earlier year. A year's satellite vegetation already shows part of that year's fires (ELF 6.6.2: pixels burned in 2010 have mean biomass 64 in the 2005 vegetation and 26 in the 2010 vegetation, while unburned pixels are near 79 in both), so the fits learned that fire burns where the vegetation already looks burned. A fire year now uses the latest data year strictly before it (1986-1990 use 1985, 1991-2000 use 1990, ...; `yearGroups()`, `lccShareForYear()`, `fitDecisionYear()`'s data year), the decision year of the structure of the model included, and every `fireYears` must be after the first of `dataYears`, with an error otherwise. The `fireYears` default therefore starts in 1986. Fits, ignition and escape alike, must be redone. Prediction is unchanged: it still uses the data year at or before the year.

- `spreadFitGoogleDriveFolder` defaults to `fireSenseUtils::spreadFitLedgerFolder()`, which follows `options(fireSenseUtils.spreadFitLedgerFolder = )`. `fireSenseUtils` floor raised to 0.2.3.9097, the first version with `spreadFitLedgerFolder()`.
- Fixed: `init` is declared in the new `.neverCache` parameter, so it is never cached, even when `.useCache` (the module's or `.globals`) lists it. It reads the spread-fit ledger on Google Drive, which is not part of the event's cache key, so a cached `init` replayed an old "fit exists" or "no fit yet" answer. Needs SpaDES.core >= 3.2.1.9037.

- Changed: the defaults are the values production already passes. `spreadIntercept` is `TRUE` (spread formula `~ 1 + ...`, free intercept with centred covariates) and `areaMultiplier` is `function(size) 10 * fireSenseUtils::multiplier(size)`, 10 times the old default, built to be `identical()` to what runs pass so their caches are unchanged. Fits that relied on the old defaults now get the intercept and the 10x buffers.

- Fixed: the structure of the spread model is decided at fit time, for the fit's decision year, and a hindcast's run of this module makes the same decision. Whether treed wetland is a spread covariate (`minCovariateProp`), the land-cover shares used to estimate fuel classes, and the dominant/secondary fuel classes are decided on the data year the last fire year uses (`fitDecisionYear()` = `max(fireYears)`; `fireSenseUtils::dataYearFor()`: the data year closest to and not after a year, the rule `yearGroups()` assigns vegetation to fire years with, now also used by `yearGroups()`), read from the per-year lists (`rstLCCs`, `flammableRTMs`, `cohortDatas`, ...), not from `sim$rstLCC_RTM`/`sim$flammableRTM` or the last element of the lists. `fireSense_dataPrepPredict` overwrites those two with the year it predicts, so a hindcast (e.g. 1985) rebuilt the spread formula on 1985 land cover and could add a `treedWetland_agb` term the fit did not have. Results of a fit are unchanged. Needs fireSenseUtils >= 0.2.3.9093 (`dataYearFor()`, `dataYearElement()`).

- `escapedFires()` moved to fireSenseUtils (exported there), so `fireSense_ELFs` counts escaped fires with the same function when it merges ELFs with too few of them. The module calls `fireSenseUtils::escapedFires()`; behaviour is unchanged. Needs a fireSenseUtils that exports `escapedFires()` (PredictiveEcology/fireSenseUtils#142).

- The `fireYears` default is `fireSenseUtils::defaultFireYears()` (the same years as before, `1985L:climateData::latestHistoricalYear()`), so `fireSense_ELFs`, which merges ELFs with too few fires over `fireYears`, takes the same default. Needs a fireSenseUtils that has `defaultFireYears()`.

- Fixed: estimating fuel classes no longer removes species without cohorts from `sppEquiv`. It was a right join to the species that have cohorts, so `sppEquiv` ended up shorter than `sppNameVector` and `sppColorVect`, and `LandR::sppHarmonize` in the nested `Biomass_core` stopped with "Length of 'sppColorVect' differs from number species in final 'sppEquiv'" (ELFs 6.1.2, 6.3.2, 7.1, 7.2, 13.2.2). `sppEquiv` keeps every species; those without cohorts have `NA` as their fuel class.

- Fixed: projected climate is requested only for canClimateData's `projectedClimateYears`; none (empty) requests none. Before, the module requested projected climate for 2011:2100 unless canClimateData's `climateGCM` was "NRV", but canClimateData needs a real model name there, so NRV runs always requested projections they never used, and stopped when the projection archive lacked years (ELFs 5.1.3 and 15.1, tile 39: "Climate data folders are missing ... 2013MSY"). NRV runs set `projectedClimateYears = integer(0)`.

- The message for an unset `.studyAreaName` comes from `reproducible::studyAreaName(notSupplied = ".studyAreaName")` (PredictiveEcology/reproducible#638), so it reads the same in every module that uses it: "`.studyAreaName` not supplied; using a hash of `<object>`: <hash>". With an older reproducible the name is the same and there is no message.

# fireSense_dataPrepFit 1.3.0

This release reworks how the fire history, climate and fuel data are prepared for fitting fireSense. Fuels are now described by the dominant and secondary tree types in each place, plus treed wetland. Rare land-cover types are grouped with similar ones, and empty inputs are dropped instead of fitted. The climate variable that best separates bad fire years is chosen for each study area. Fire records come from the national fire databases through one shared tool, and the default fire years now run from 1985 to the latest year with climate data.

Several errors are fixed that could quietly feed a fit the wrong data: neighbouring regions' settings leaking into a run, old cached results surviving a refit or a change in a helper function, rock not counted as non-flammable, and fire points outside the study area. New options support validation (holding back part of the fire history) and fitting with an intercept. Settings that did nothing were removed, and the other fireSense modules are referred to by their new lower-case names.

- Fixed: the nested `Biomass_borealDataPrep` runs no longer receive the parent sim's `ecoregionLayer` or `ecoregionRst`. With `localEcozones` in the run, whether the fit used its local regions depended on module load order; the fit now always uses `Biomass_borealDataPrep`'s default ecoregions.

- Fixed: `Init()` builds the single-ELF objects (`sppEquiv`, `sppNameVector`, `sppColorVect`, `nonForestedLCCGroups`, `missingLCCgroup`) from the run's own ELF's ledger row (`sim$.ELFind`), not from every row that intersects the study area. Before, the neighbours' rows were merged into `sppEquiv` and `sppNameVector`, and `nonForestedLCCGroups`/`missingLCCgroup` stayed the module default (`nf`) whenever a neighbour was read, so `fireSense_ignitionFit` fitted `nf` and `fireSense_ignitionPredict` stopped with "column not found: [nf]". The per-ELF lists (`sppEquivs`, `sppNameVectors`, `nonForestedLCCGroupsList`, `missingLCCgroupList`) still hold every row. Without `.ELFind`, or with no row for it, the behaviour is unchanged.

- Fixed: `spreadFitPreRun` is declared as an input (it was only an output), so the ledger rows `Init()` reads are in the cache keys of the cached events (`dataPrepBuild`, `prepSpreadFitData`, ...). Before, a cache entry saved before an ELF was refitted restored its old ledger row over the new one on a hit, and prediction used stale parameters (ELF 14.3: the old per-class fit instead of the dom/sec fit, then `spreadPredict` "dom_agb_Pn_po.Ps_me not found"). `studyAreaWithSpreadParams` is derived from `spreadFitPreRun` in `Init()`, so keying the latter keys both.

# fireSense_dataPrepFit 1.2.0.9025

- `Init()` no longer stops with "sppColVect has unique colour values for a single species" when the SpreadFit ledger rows that intersect the study area (the own ELF and its neighbours) give one species different colours. It keeps one colour per species, from the own ELF's row (`sim$.ELFind`, now a declared optional input) or else the first row's, and messages the species that differed.

# fireSense_dataPrepFit 1.2.0.9024

- A spread covariate that is empty is dropped (`fireSenseUtils::emptySpreadCovariates()`): all zero, or, for a fuel class, all on the `logMinB()` floor, which a column sum never saw (a fuel class with no biomass in the buffers is 3.6 everywhere). Spread climate is no longer rounded to whole numbers by `fireSenseUtils::climateRasterToDataTable()`: the x1000 integer storage is the only rounding, as in `fireSense_dataPrepPredict`. Fits change and cached fits re-key (`emptySpreadCovariates` is in `prepSpreadFitData`'s `.cacheExtra`). Needs the `fireSenseUtils` change in PredictiveEcology/fireSenseUtils (floor to be set once it has a version).

# fireSense_dataPrepFit 1.2.0.9023

- New parameter `spreadIntercept` (default `FALSE`): with `TRUE` the spread formula is `~ 1 + ...`, so `fireSense_spreadFit` fits a free intercept with centred covariates (`fireSenseUtils::spreadInterceptTxt`) and the coefficients describe variation about the centre. Covariates are rescaled to 0-1, so without an intercept the level of the linear predictor is set by the coefficients alone and the climate coefficient trades off against the fuel and non-forest ones (ELF 13.1: the other coefficients explain a median 73% of CMD's variance in a final population). `FALSE` keeps the formula string `~ 0 + ...` byte for byte. Needs fireSenseUtils >= 0.2.3.9083 (PredictiveEcology/fireSenseUtils#131).
- New parameter `minCovariateProp` (default `0.05`): a land-cover class covering less than this share of the ELF's flammable pixels (most recent data year) gets no spread coefficient of its own. A rare non-forest class joins the non-forest group nearest its burn rate; with less treed wetland than this there is no `treedWetland_agb` and its tree AGB stays in `dom_agb_*`/`sec_agb_*`. Treed wetland is under 5% in 7 of the 10 fitted ELFs. Needs fireSenseUtils >= 0.2.3.9081 (PredictiveEcology/fireSenseUtils#129). Fits and cached `dataPrepBuild`/`prepSpreadFitData` results of ELFs whose covariates change are invalid.
- Fixed: with one fitted ELF in the SpreadFit ledger, `Init()` now sets `nonForestedLCCGroups` and `missingLCCgroup` to that
  ELF's groups, so this run's ignition and escape fits use the same non-forest columns (`nfLCC_*`) that
  `fireSense_dataPrepPredict` builds for prediction. Before, they kept the module default (`nf`), and
  `fireSense_ignitionPredict` stopped with "column not found: [nf]".
- `youngAge` is resolved for each fire year, as it was before February 2026, instead of once per data year. `prepare_SpreadFit()` builds the fuels with `fireSenseCovariatesCreate(youngAge = FALSE)` (no `youngAge`, nothing zeroed at the data year) and puts `youngAge` in each fire year's annual table from `fireSenseUtils::youngAgeAtYear()`: the data year's time since disturbance aged to that year, reset by every fire since (all of `firePolysForAge`, not only the fitted buffers); `NA` time since disturbance is not young. `prepare_IgnitionFit()` does the same for the ignition (and escape) covariates with `fireSenseUtils::prepare_FuelCovsCoarseByYear()`, aggregating the per-year values to the `igAggFactor` grid. `nonForestCanBeYoungAge = FALSE` now stops in both. Needs the `fireSenseUtils` change in PredictiveEcology/fireSenseUtils#119 (floor to be set once it has a version). Spread and ignition fits made with the data-year `youngAge`, and cached `prepSpreadFitData` and ignition covariates, are invalid.

- The pooled `other_agb` spread covariate is gone and `fuelCovariates = "domSecOther"` is renamed `"domSecWetland"` (now the default): spread fuels are `dom_agb_<class>`, `sec_agb_<class>` and `treedWetland_agb`. Needs the `fireSenseUtils` change that renames the value (PredictiveEcology/fireSenseUtils#116). Spread fits made with `other_agb` need refitting, and cached `prepSpreadFitData` results change.

- New parameter `heldOutFold` (`NA`, `1` or `2`; the same parameter as in `fireSense_spreadFit`). With `1` or `2`, `Init()` does not read the SpreadFit ledger: `sim$spreadFitPreRun` stays NULL and `mod$haveSpreadFit` is FALSE, so the fold derives its own species, fuel and climate objects. `paramCheckOtherMods()` stops if `fireSense_spreadFit` has a different value; set all three modules with `.globals = list(heldOutFold = ...)`.

- `snow` is no longer a `reqdPkgs`: nothing used it, and attaching it printed two "partial argument match of 'along'" warnings per run (from snow's `.onLoad()`) under `warnPartialMatchArgs = TRUE`.
- `fireSense_EscapeFit` no longer exists (`fireSense_ignitionFit` fits ignition and escape): it is removed from the `whichModulesToPrepare`
  default (now `fireSense_ignitionFit` and `fireSense_spreadFit`) and naming it stops with a message. Preparing `fireSense_ignitionFit`
  schedules `prepEscapeFitData` as well; the event and its caching are unchanged.

- `whichModulesToPrepare` default and comparisons use the renamed `fireSense_ignitionFit` and `fireSense_spreadFit` (formerly
  `fireSense_IgnitionFit`, `fireSense_SpreadFit`). A project setting `whichModulesToPrepare` must use the new names.


- `forestedLCC`, `cutoffForYoungAge`, `nonForestCanBeYoungAge`, `flammabilityThreshold`, `fuelClassCol`
  and `igAggFactor` now default to `fireSenseUtils::fireSenseForestedLCC`, `fireSenseYoungAgeCutoff`,
  `fireSenseNonForestCanBeYoungAge`, `fireSenseFlammabilityThreshold`, `fireSenseFuelClassCol` and
  `fireSenseIgAggFactor`, the same values as before but from the single source of truth also used by
  `fireSense_dataPrepPredict`. New parameter `scanfiVersion` (default `fireSenseUtils::fireSenseSCANFIVersion`,
  `"V3"`) is passed to `fireSenseUtils::makeFireSenseLCC()`. `fireSenseUtils:::fireSenseCovariatesCreate` is
  now called as `fireSenseUtils::fireSenseCovariatesCreate` (it is exported). Needs
  `fireSenseUtils@development (>= 0.2.3.9062)`. Version 1.2.0.9018.
- Fixed: `nonflammableLCC`'s default (`c(0, 20, 31, 32, 33)`) missed SCANFI's rock/exposed code
  (`30`), so rock entered fits as flammable non-forest. The default now comes from
  `fireSenseUtils::fireSenseNonflammableLCC`, the single source of truth `makeFireSenseLCC()`
  also uses. Needs `fireSenseUtils@development (>= 0.2.3.9060)`. Version 1.2.0.9017.
- New parameter `fuelCovariates` (default `"domSecOther"`): `prepare_SpreadFit()` now builds the
  spread covariates as `dom_agb_<class>`/`sec_agb_<class>` (the ELF's two fuel classes with the
  most total treed AGB), `other_agb` and `treedWetland_agb`, chosen once per ELF by the new
  `fireSenseUtils::chooseDomSecFuelClasses()` and recorded in `sim$fuelClassRoles`. `rstLCC` is
  now passed to `fireSenseCovariatesCreate()` (previously never passed, so `treedWetland` never
  appeared). `fuelCovariates = "species"` keeps the previous one-column-per-fuel-class behaviour.
  `chooseDomSecFuelClasses()` is added to the `prepSpreadFitData` cache key (`.useCacheArgs`).
  Needs `fireSenseUtils@development (>= 0.2.3.9057)`. Version 1.2.0.9016.
- A cached `prepSpreadFitData` event, or cached `harmonizeFireData()` call, now re-runs when a fireSenseUtils function it calls changes: they are keyed on those functions (`.useCacheArgs`, `fireSenseUtils::harmonizeFireDataDeps()`). Requires fireSenseUtils >= 0.2.3.9053. Version 1.2.0.9015.
- `spreadFitFilename` now defaults to `"latest"`: each polygon's fit comes from the most recent ledger file in
  `spreadFitGoogleDriveFolder` that has it (`fireSenseUtils::latestSpreadFits()`, which reads only the
  current model's files, `fireSenseParams_*<fireSenseUtils::spreadFitFileTag>.rds`). So "this ELF has a
  fit" means some such file has it. A named file is read as before. Needs reproducible >= 3.2.1.9042, whose `CacheGeo()` re-reads a local ledger file that has
  changed. Version 1.2.0.9014.
- `prepare_SpreadFit()` built the spread formula's RHS as `climate + youngAgeTxt + vegCols`, but `vegCols`
  (derived from `fireSenseVegData`) already includes a `youngAge` column whenever
  `fireSenseUtils::fireSenseCovariatesCreate()` finds young forest or non-forest pixels. The formula then
  listed `youngAge` twice; `terms()` silently drops the duplicate, leaving one fewer distinct term than the
  covariates actually used downstream. `youngAgeTxt` and the spread climate variable are now excluded from
  `vegCols` before building the RHS. Version 1.2.0.9013.
- `prepare_SpreadFitFire_Vector()` filtered `spreadFirePolys` by pixel size only, while `spreadFirePoints`
  was filtered with `escapedFires()` (pixel size and `escapeSizeHa`, PR #44). A fire between one pixel and
  `escapeSizeHa` then survived in the polygons but not the points, and `fireSenseUtils::harmonizeFireData()`
  stopped with "spread fire point and poly harmonization error in dataPrepFit". `spreadFirePolys` is now
  filtered with `escapedFires()` too. Version 1.2.0.9012.
- New parameter `escapeSizeHa` (default 50). A fire counts as escaped when it reached that size, in the
  escape model's response and in the fires the spread model is fitted to; before, any fire larger than one
  pixel (about 6 ha) counted. New output `nonEscapedFireSizesHa`: the study area's natural-cause fire sizes
  below it, for fireSense to size non-escaped ignitions. Version 1.2.0.9011.
- The default fire years are now 1985 to the latest year with historical climate
  (`climateData::latestHistoricalYear()`, 2024 today), and the default `dataYears` are 1985, 1990, 2000, 2010
  and 2020. The old default, 2002:2025, ran past the climate data, so every project had to set `fireYears`.
  fireregimetools is floored at 0.1.0.9008 (FOR-CAST main), which reads only the study area's part of the fire
  records. Version 1.2.0.9010.

- `climateVariables` and `rasterToMatchLarge` are now declared inputs. `.inputObjects` sets both, and a cached
  `.inputObjects` restores only declared inputs, so on a cache hit they vanished: canClimateData then failed with
  "`.l` must be a list, not NULL" (the Mackenzie relaunch, 2026-09-23), although the first run had worked. A new
  test fails if `.inputObjects` assigns any object that is not a declared input.

## Climate variables

- `climateVariablesForFire` now defaults to `ignition = c("CMD", "cumMDC", "CMD_sm", "CMD_sp")` (IgnitionFit's xgboost uses
  them all) and `spread = "auto"`. Unless supplied, `climateVariables` (what canClimateData prepares) is built from
  it, so the two agree and a user need not choose; canClimateData keeps its own default when used alone. Names
  are accepted with or without underscores.
- `spread = "auto"` picks, per study area, the candidate that best separates the bad fire years: the AUC of
  the top quarter of fire years (by area burned) against the rest, the Spearman correlation breaking ties. Below
  an AUC of 0.6 no variable separates them, and the first candidate is used, with a warning. The scores are
  the new output `spreadClimateSelection`.
- When predicting from existing fits of several ELFs, their spread variables may differ; every one is
  prepared (the union), instead of stopping.

- The non-xgboost ignition path is removed, as in fireSense_IgnitionFit. `prepare_IgnitionFit()` no longer
  builds `fireSense_ignitionFormula`; that branch used an object that was never defined, so it could only
  stop with an error. Removed with it: parameter `modelAlgorithm` and output `fireSense_ignitionFormula`.
- Removed, because the module declared them but never read them: parameters `igFocalFactor`,
  `useCentroids`, `.plotInterval`, `.saveInitialTime`, `.saveInterval`, and input `studyAreaReporting`.
  Stop setting them.
- Removed `dataPrepInit()`, which has had no caller since its event was removed. A length-one
  `climateVariablesForFire` is therefore not expanded to `ignition` and `spread`, and its names are not
  checked against `historicalClimateRasters`: supply both elements. Version 1.2.0.9007.

- Dead code removed (`Save()`, `rmMissingPixels()`, and the module copies of `putBackIntoRaster()` and
  `calcNonForestYoungAge()`, which live in `fireSenseUtils`), every function documented, metadata
  descriptions and the manual brought up to date. No change in behaviour.

- `dataPrepBuild` now always clips `ignitionFirePoints` to the study-area polygon, via the new
  `clipPointsToStudyArea()`. The clip used to run only inside an `if (!same.crs(points, rasterToMatch))`
  branch, and clipped to the `rasterToMatch` rectangle rather than the polygon, so points that arrived
  already in the raster's CRS were never clipped at all. `prepare_IgnitionFit()` asserts that every
  ignition point is within the study area, and ELF 5.1.2 failed it three times on a single NFDB point
  618 m outside the polygon but inside the raster extent. Version 1.2.0.9006.

- `.inputObjects` no longer stops with `object 'LCC' not found` when `rstLCCs` is supplied. Its per-year
  step returned the land cover and flammable proportion it builds whether or not it had built them; a
  supplied `rstLCCs` (with its `propFlammables`) is now left as it is. Version 1.2.0.9005.

- `init` is split in two. `init` keeps the Google Drive check for an existing fit (it cannot be cached,
  because caching would freeze that answer) and schedules a new `dataPrepBuild` event, which holds the
  land-cover, flammability, fuel-class, landcover-table and time-since-disturbance work. `dataPrepBuild`
  can be cached (add it to `.useCache`), so a warm cache no longer rebuilds all of it on every run
  (6.6 minutes per ELF observed). It runs at priority 0, straight after `init` and before other modules'
  `init` events, which is where the same work ran before. Results are unchanged with a cold or a warm
  cache. New parameter `.useCacheArgs` passes the LandR and fireSenseUtils functions `dataPrepBuild` calls
  as `.cacheExtra`, so a change to one of them re-runs the event. Version 1.2.0.9004.

- The cached `fuelClassPrep()` step passed `.omitArgs` (a typo for `omitArgs`) to `Cache()`. With caching on
  the two rasters it meant to omit were digested every time; with caching off (`spades.useCache = "eventsOnly"`)
  the stray argument made `Cache()`'s bypass call the result as a function (`could not find function "FUN"`).
  Version 1.2.0.9003.

- `fireRecordShapefile()` calls `reproducible::preProcess()` by its full name. caret, a
  fireSense_IgnitionFit dependency, defines its own `preProcess()` generic; attached after reproducible
  it masked the bare name, and the fire-record download stopped with 'argument "x" is missing, with no
  default'.
- Fire records are read with `fireregimetools` and downloaded with `reproducible::preProcess()`, so
  `reproducible::preProcessCheckURLs()` can recheck them against the server. NFDB ignition points come
  from `current_version/NFDB_point_shp.zip`; the URL used before (`NFDB_point.zip`) returns HTTP 404, so
  no NFDB release newer than the local copy could be fetched. NBAC perimeters still come from the newest
  release, and its URL is now part of the Cache key.

# fireSense_dataPrepFit 1.2.0

First release from `development` since `main` was last updated (2023-02-07). Full history: https://github.com/PredictiveEcology/fireSense_dataPrepFit/compare/4b4e921...v1.2.0

## Breaking changes

- Removed input `cohortData2001` (data.table).
- Removed input `cohortData2011` (data.table).
- Removed input `flammableRTM` (RasterLayer).
- Removed input `pixelGroupMap2001` (RasterLayer).
- Removed input `pixelGroupMap2011` (RasterLayer).
- Removed input `rstLCC` (RasterLayer).
- Removed input `standAgeMap2001` (RasterLayer).
- Removed input `standAgeMap2011` (RasterLayer).
- Input `ignitionFirePoints` is now `SpatVector` (was `list`).
- Input `rasterToMatch` is now `SpatRaster` (was `RasterLayer`).
- Input `studyArea` is now `SpatVector` (was `SpatialPolygonsDataFrame`).
- Removed output `firePolys` (list).
- Removed output `nonForest_timeSinceDisturbance2001` (RasterLayer).
- Removed output `nonForest_timeSinceDisturbance2011` (RasterLayer).
- Removed output `terrainDT` (data.table).
- Output `ignitionFitRTM` is now `SpatRaster` (was `RasterLayer`).
- Removed parameters: `.plotInitialTime`, `ignitionFuelClassCol`, `missingLCCgroup`, `spreadFuelClassCol`.

## New features

- New inputs: `climateVariablesForFire`, `cohortDatas`, `historicalFireRaster`, `missingLCCgroup`, `pixelGroupMaps`, `propFlammables`, `rasterToMatch_biomassParam`, `rstLCCs`, `spreadFirePolys`, `spreadFitAdditionalColNames`, `standAgeMaps`, `studyAreaReporting`, `studyArea_biomassParam`.
- New outputs: `climateVariables`, `climateVariablesForFire`, `flammableRTM`, `flammableRTMs`, `fuelClassTable`, `ignitionFirePoints`, `landcoverDTs`, `lightningMaps`, `missingLCCgroup`, `nonForest_timeSinceDisturbance`, `nonForest_timeSinceDisturbances`, `nonForestedLCCGroups`, `propFlammable`, `rstLCC`, `rstLCC_RTM`, `rstLCCs`, `sppColorVect`, `sppEquiv`, `sppNameVector`, `spreadFirePolys`, `spreadFitPreRun`, `standAgeMap`, `studyAreaWithSpreadParams`.
- New parameters: `bufferForFireRaster`, `dataYears`, `estimateFuelClasses`, `flammabilityThreshold`, `fuelClassCol`, `igFocalFactor`, `modelAlgorithm`, `spreadFitFilename`, `spreadFitGoogleDriveFolder`, `targetFuelClasses`, `useRasterizedFireForSpread`.

## Dependencies

- No longer depends on `spatialEco`.
- Now depends on `LandR`, `Require`, `SpaDES.project`, `climateData`, `reproducible`, `terra`.

## Testing

- testthat suite and CI (`testthat-module`), including a snapshot of the module's inputs, outputs and parameters in `tests/testthat/test-metadata.R`.
