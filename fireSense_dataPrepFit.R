defineModule(sim, list(
  name = "fireSense_dataPrepFit",
  description = "Prepare data required by `fireSense_ignitionFit` (ignition and escape) and `fireSense_spreadFit`.",
  keywords = "fireSense",
  authors = c(
    person("Ian", "Eddy", role = c("aut", "cre"), email = "ian.eddy@nrcan-rncan.gc.ca"),
    person("Eliot", "McIntire", email = "eliot.mcintire@nrcan-rncan.gc.ca", role = "aut"),
    person(c("Alex", "M"), "Chubaty", role = "ctb", email = "achubaty@for-cast.ca")
  ),
  childModules = character(0),
  version = list(fireSense_dataPrepFit = "1.3.0.9047"),
  timeframe = as.POSIXlt(c(NA, NA)),
  timeunit = "year",
  citation = list("citation.bib"),
  documentation = deparse(list("README.md", "fireSense_dataPrepFit.Rmd")),
  loadOrder = list(before = c("Biomass_speciesData", "Biomass_borealDataPrep", "Biomass_speciesParameters")),
  reqdPkgs = list("data.table", "digest", "fastDummies", "googledrive", "httr2", "qs2", "Require",
                  "PredictiveEcology/reproducible@development (>= 3.2.1.9042)", # CacheGeo re-reads a changed local file
                  "PredictiveEcology/climateData@development (>= 2.2.3.9006)",
                  "PredictiveEcology/fireSenseUtils@development (>= 0.2.3.9202)", # 9202: readFitLedger(), moduleDoFit(); readSpreadFitLedger() is gone (fireSenseUtils#273); 9196 (fireSenseUtils#265): climateCurvePars(), addClimateCurve(), softplus(), climateTermCols(), isClimateTermCol(), ledgerClimateCurvePars(); 9190: modelledFires() (fireSenseUtils#261; set to the real version after merge); 9186: splitSpreadClimate(), climateSplitCols(), climateSplitRefPixels(), isClimateSplitCol() (fireSenseUtils#244); 9184: addCoreFraction(), coreFractionByYear() (moved from this module); 9179: readSpreadFitLedger(escapeDefinition), since replaced by readFitLedger(); 9169: fitDataNeeded() (#234); 9161: coreFractionTxt; 9159: climateCovRanges Tmaxsm, PPTsm (#224); 9141: spreadFitLedgerInputs(), spreadFitLedgerInputLists(); 9135: fireSenseFireCauses; 9131: fireCauseCodes(); 9130: climateRasterToDataTable(Index) reads only those cells; 9128: burnableHaTxt
                  "FOR-CAST/fireregimetools@main (>= 0.1.0.9008)",
                  "ggplot2", "methods", "parallel", "purrr", "raster", "sf", "sp", "stats", "utils",
                  "PredictiveEcology/LandR@development (>= 1.2.0.9069)", # prepInputsDisturbanceYear(sources)
                  "PredictiveEcology/SpaDES.core@development (>= 3.2.1.9073)",
                  "PredictiveEcology/SpaDES.project@development",
                  "PredictiveEcology/SpaDES.tools@development (>= 2.1.1.9000)",
                  "terra"),
  parameters = bindrows(
    defineParameter("areaMultiplier", c("numeric", "name", "call"),
                    ## `function(size) 10 * fireSenseUtils::multiplier(size)`, built so its 4th element (where a
                    ## parsed `function` call keeps a srcref) is NULL: identical() to
                    ## bquote(function(size) .(10) * fireSenseUtils::multiplier(size)) and so the same cache digest
                    as.call(list(as.name("function"), as.pairlist(alist(size = )),
                                 quote(10 * fireSenseUtils::multiplier(size)), NULL)),
                    NA, NA,
                    paste("Size of the unburned buffer sampled around each fire: a scalar (buffer area is",
                          "`areaMultiplier * fireSize`) or a quoted function of `fireSize`. The default is",
                          "`function(size) 10 * fireSenseUtils::multiplier(size)`, 10 times",
                          "`fireSenseUtils::multiplier`; smaller multipliers gave wrong fits.",
                          "See `?fireSenseUtils::bufferToArea`.")),
    defineParameter("bufferForFireRaster", "numeric", 1000, 0, NA,
                    paste("Buffer distance within which separate patches of burned pixels count as one fire.",
                          "Only used when `useRasterizedFireForSpread = TRUE`.")),
    defineParameter("ageDisturbanceSources", "character", "NFDB", NA, NA,
                    paste("Which records reset stand age and `youngAge` at the last stand-replacing disturbance.",
                          "`\"NFDB\"` (default): as before (NFDB fire polygons for the per-year stand ages; `firePolysForAge`",
                          "or `historicalFireRaster` for `youngAge`). `\"all\"` (opt in): every record",
                          "`LandR::prepInputsDisturbanceYear()` uses (NFDB, NBAC, CanLaD, NTEMS and Pre-CanLaD fire and harvest), or",
                          "record names (any of `\"NFDB\"`, `\"NBAC\"`, `\"CanLaD\"`, `\"NTEMS\"`, `\"PreCanLaD\"`; a lone `\"NFDB\"` is the",
                          "default), for the per-year `standAgeMaps` and a new `disturbancePixelsByYear`. Same parameter as in",
                          "Biomass_borealDataPrep, which must match when both are in the simulation",
                          "(`SpaDES.core::paramCheckOtherMods()`); set it in `.globals` to set both. Its own parameter, so a",
                          "hindcast without Biomass_borealDataPrep builds `youngAge` as the fit did.")),
    defineParameter("cutoffForYoungAge", "numeric", fireSenseUtils::fireSenseYoungAgeCutoff, NA, NA,
                    "Age at and below which pixels are considered 'young' (`young <- age <= cutoffForYoungAge`)"),
    defineParameter("dataYears", "integer", c(1985L, 1990L, 2000L, 2010L, 2020L), NA_integer_, NA_integer_,
                    paste("Two or more increasing years for which vegetation, land cover and stand age are built",
                          "(`cohortDatas`, `rstLCCs`, `standAgeMaps`, ...).",
                          "Each fire year uses the latest data year strictly before it (a year's satellite vegetation already",
                          "shows part of that year's fires), so every `fireYears` must be after the first,",
                          "and every data year needs at least one fire year before the next data year.")),
    defineParameter("estimateFuelClasses", "logical", TRUE, NA, NA,
                    paste("Estimate fuel classes with `fireSenseUtils::assessFuelClasses`? Skipped if the user supplies",
                          "`nonForestedLCCGroups`, `fuelClassTable` or a `FuelClass` column that differs from LandR's,",
                          "or if a previous SpreadFit exists for the study area.")),
    defineParameter("fireYears", "integer", fireSenseUtils::defaultFireYears(), NA, NA,
                    paste("Years of fire records to use for fitting. All must be after the first of `dataYears`,",
                          "and `historicalClimateRasters` must cover all of them. The default runs from 1986, the",
                          "year after the first SCANFI V2 year, to the latest year with historical climate for every tile",
                          "(`fireSenseUtils::defaultFireYears()`); climate is the last of the inputs to reach a year.",
                          "`fireSense_ELFs` takes its `fireYears` default from the same function.")),
    defineParameter("flammabilityThreshold", "numeric", fireSenseUtils::fireSenseFlammabilityThreshold, 0, 1,
                    paste("Minimum proportion of flammable fine-resolution land cover for a `rasterToMatch`",
                          "pixel to be flammable. Only used when `rstLCCs` is built here.")),
    defineParameter("forestedLCC", "numeric", fireSenseUtils::fireSenseForestedLCC, NA, NA,
                    paste("Forested land cover classes - these differ from non-forest because the biomass",
                          "and composition of fuels are taken into account by fireSense, while non-forest",
                          "classes are treated categorically")),
    defineParameter("igAggFactor", "numeric", fireSenseUtils::fireSenseIgAggFactor, 1, NA,
                    "Aggregation factor (number of `rasterToMatch` cells per side) for the ignition and escape covariates."),
    defineParameter("escapeSizeHa", "numeric", 50, 0, NA,
                    paste("Size (ha) of the whole fire polygon at and above which a fire escaped, and the smallest fire",
                          "the spread model is fitted to. The escape model's response is the core ignitions that became a",
                          "fire polygon of at least this size (`fireSenseUtils::escapeIgnitionPoints()`). Smaller fires' sizes",
                          "become `nonEscapedFireSizesHa`. Checked against `escapeSizeHa` of the other modules",
                          "(`SpaDES.core::paramCheckOtherMods()`), which must match.")),
    defineParameter("fireCauses", "character", fireSenseUtils::fireSenseFireCauses, NA, NA,
                    paste("Cause groups of the fires all three models use: `\"natural\"`, `\"unknown\"`, `\"human\"`, `\"other\"`",
                          "(`fireSenseUtils::fireCauseCodes()` maps them to NFDB `CAUSE` and NBAC `FIRECAUS` values; a missing cause is",
                          "`\"unknown\"`). Sets the ignition points, the polygons that add an ignition and an escape, and the",
                          "polygons the spread model is fitted to. Checked against `fireCauses` of the other modules",
                          "(`SpaDES.core::paramCheckOtherMods()`), which must match. The ledger rows record it, and `\"latest\"` uses only fits made with the run's.")),
    defineParameter("fuelClassCol", "character", fireSenseUtils::fireSenseFuelClassCol, NA, NA,
                    "the column in `sppEquiv` that defines unique fuel classes. A column ",
                    "named `FuelClass` exists in the `LandR::sppEquivalencies_CA` and will be used ",
                    "by default. To change the `FuelClass` classifications, add a column to that table, ",
                    "or to `sim$sppEquiv` and then modify this `fuelClassCol` parameter"),
    defineParameter("fuelCovariates", "character", c("domSecWetland", "species"), NA, NA,
                    paste("How the spread-fit fuel covariates are represented. `\"domSecWetland\"` (default):",
                          "`dom_agb_<class>` and `sec_agb_<class>` (the two fuel classes with the most",
                          "total treed AGB over the fit study area) and `treedWetland_agb` (all tree AGB on",
                          "treed-wetland pixels, removed from dom/sec there); other classes are not covariates; see",
                          "`fireSenseUtils::fireSenseCovariatesCreate()`. `\"species\"`: the previous one",
                          "column per fuel class. `fireSense_dataPrepPredict` follows whichever a fit used;",
                          "this is not a parameter there.")),
    defineParameter("minBufferSize", "numeric", 5000, NA, NA,
                    paste("Minimum number of cells in each fire's burned-plus-buffer sample, applied after `areaMultiplier`.")),
    defineParameter("minBurnableFireSizeHa", "numeric", NA_real_, 0, NA,
                    paste("A fire's spread-fit target size is its burned area on burnable pixels (`landcoverDTs`), the only",
                          "pixels the fit can burn, not its polygon area. A fire with less than this (ha) on burnable",
                          "pixels is left out of the spread fit (`fireBufferedListDT`); it stays in the escape data.",
                          "`NA` (default) is `escapeSizeHa`: the spread objective scores only fires of at least",
                          "`escapeSizeHa` (`fireSenseUtils::escapeSizePixels()`), so smaller ones would only add",
                          "unscored buffers.")),
    defineParameter("minCovariateProp", "numeric", 0.05, 0, 1,
                    paste("A land-cover class covering less than this proportion of the ELF's flammable pixels",
                          "(most recent data year) is too rare to estimate a spread coefficient for. A non-forest class",
                          "joins the non-forest group nearest its burn rate instead of being clustered on its own",
                          "(`fireSenseUtils::assessFuelClasses()`); with less treed wetland than this there is no",
                          "`treedWetland_agb` and its tree AGB stays in `dom_agb_*`/`sec_agb_*`",
                          "(`fireSenseUtils::fireSenseCovariatesCreate()`). `0` keeps every class.")),
    defineParameter("nonflammableLCC", "numeric", fireSenseUtils::fireSenseNonflammableLCC, NA, NA,
                    paste("Non-flammable classes in `rstLCCs`; the default,",
                          "`fireSenseUtils::fireSenseNonflammableLCC`, is no data, water, rock,",
                          "snow/ice and barren land.")),
    defineParameter("nonForestCanBeYoungAge", "logical", fireSenseUtils::fireSenseNonForestCanBeYoungAge, NA, NA,
                    paste("if TRUE, burned non-forest will be treated as `youngAge`. Recommended to be TRUE",
                          "as burned forest is often classified as non-forest. `youngAge` is resolved for each fire",
                          "year from the data year's time since disturbance, which covers forest and non-forest",
                          "alike, so `FALSE` is not supported and stops the spread and ignition preparation.")),
    defineParameter("scanfiVersion", "character", fireSenseUtils::fireSenseSCANFIVersion, NA, NA,
                    paste("SCANFI land-cover version for non-forest land cover, `\"V2\"` or `\"V3\"`.",
                          "Passed to `fireSenseUtils::makeFireSenseLCC()`.")),
    defineParameter("seedVegInit", "numeric", 1, NA, NA,
                    paste("Seed for the random draws of the nested `Biomass_borealDataPrep` runs that rebuild",
                          "`cohortDatas` and `pixelGroupMaps` (the age and biomass models fit to a random subset of",
                          "at most 50 rows per ecoregion x species; the choice of replacement land cover). It is the",
                          "nested module's `.seed` for its `init` event, so the same seed gives the same vegetation on",
                          "every machine, and it is part of that event's cache key. `NA`: no seed, as before (each run",
                          "draws afresh; a cache hit replays its first draw). Change it to see how much the in-filling",
                          "of missing data moves the results.")),
    defineParameter("sppEquivCol", "character", "LandR", NA, NA,
                    "column name in `sppEquiv` object that defines unique species in `cohortData`"),
    defineParameter("heldOutFold", "integer", default = NA,
                    desc = paste("NA (default): unchanged. `1` or `2`: a cross-validation fold is being fitted",
                                 "(the same parameter as in `fireSense_spreadFit`), so the SpreadFit ledger is not relevant",
                                 "and `Init()` does not read it: `sim$spreadFitPreRun` stays NULL and this module derives",
                                 "the species, fuel and climate objects itself, as for an unfitted study area.",
                                 "Set it for every fireSense module at once with `.globals = list(heldOutFold = 1L)`;",
                                 "`Init()` stops if `fireSense_spreadFit` has a different value. Any other value is an error.")),
    defineParameter("doFit", "logical", default = FALSE,
                    desc = paste("The same parameter as in `fireSense_spreadFit`: FALSE (default) never fits, and `Init()`",
                                 "stops, before any data preparation, when the SpreadFit ledger (`spreadFitFilename`, or the newest production fits when",
                                 "that file is missing or empty) has no",
                                 "fit for this ELF; NA fits only an ELF without a ledger fit; TRUE always refits. When",
                                 "this ELF's ledger fit is reused (FALSE, or NA with a ledger row), the spread formula",
                                 "takes that fit's climate variable(s); when it is fitted, `climateVariablesForFire$spread`",
                                 "as given (`\"auto\"`: chosen afresh). Set it for every fireSense module at once with",
                                 "`.globals = list(doFit = ...)`.")),
    defineParameter("skipUnusedFitPrep", "logical", default = TRUE,
                    desc = paste("TRUE (default): a job that cannot fit, validate, profile or hold out a fold",
                                 "(`fireSenseUtils::fitDataNeeded()`: `doFit` FALSE, no `heldOutFold`, `fireSense_spreadFit`'s `mode`",
                                 "without \"validate\" or \"profile\") leaves out the spread covariates, the slowest step and the one",
                                 "only a fit reads, and makes only the spread fire data (`prepSpreadFitFireData`: the fire polygons,",
                                 "`escapeFireSet`) that the ignition and escape data need. The ignition and escape prep",
                                 "(`prepIgnitionFitData`, `prepEscapeFitData`) follows `fireSense_ignitionFit`'s own `doFit`: left out",
                                 "when it is FALSE (the ledger's fits are used), and then so is `prepSpreadFitFireData`; run when it is",
                                 "TRUE or NA. `ignitionFirePoints` and `nonEscapedFireSizesHa` are still made, from the input points.",
                                 "FALSE: prepare everything, as before this parameter existed.",
                                 "The same parameter of `fireSense_spreadFit`: set it for both with",
                                 "`.globals = list(skipUnusedFitPrep = FALSE)`; init stops if they differ on it or on `doFit`",
                                 "(`fireSense_ignitionFit`'s `doFit` may differ: refit one model, read the other's ledger fit).",
                                 "Not part of the cache keys."),
                    cacheKey = FALSE),
    defineParameter("saveFitTables", "character", character(0), NA, NA,
                    paste("Which fit tables to write to `outputPath(sim)` as qs2 files, `\"ignition\"`",
                          "(`fireSense_ignitionCovariates`) and/or `\"escape\"` (`fireSense_escapeCovariates`); default none.",
                          "Each file is the exact table the fit is trained on (every covariate, `pixelID`, `year`, the response),",
                          "named for the table and the run's ELF (`sim$.ELFind`), and listed in `outputs(sim)`.",
                          "They are written by their own, never cached event after the prep events, so a cached",
                          "`prepIgnitionFitData` still writes them. Changes no table. Not part of the cache keys."),
                    cacheKey = FALSE),
    defineParameter("spreadClimateCandidates", "character",
                    c(fireSenseUtils::defaultClimateVariablesForFire$ignition, "Tmax_sm", "PPT_sm"), NA, NA,
                    paste("The climate variables `climateVariablesForFire$spread = \"auto\"` chooses among (ClimateNA names,",
                          "with or without underscores). Not the ignition variables: those are `climateVariablesForFire$ignition`,",
                          "which IgnitionFit uses whole. Their layers are prepared with the others (`.inputObjects`), but only the",
                          "chosen one enters the spread tables. Ignored unless `spread` is \"auto\". Each must increase with",
                          "dryness, except precipitation (`PPT*`), which decreases. Changing it re-runs the cached events,",
                          "like any other parameter. Default: the default ignition variables, summer maximum temperature",
                          "(`Tmax_sm`) and summer precipitation (`PPT_sm`).")),
    defineParameter("spreadFitGoogleDriveFolder", "character",
                    fireSenseUtils::spreadFitLedgerFolder(),
                    NA, NA, paste("URL of the Google Drive folder holding the ledger of previous SpreadFit results",
                                  "(`spreadFitFilename`), read with `reproducible::CacheGeo`.")),
    defineParameter("spreadFitFilename", "character", "latest",
                    NA, NA, paste("Name of the ledger file in `spreadFitGoogleDriveFolder`: study area polygons with",
                                  "their fitted SpreadFit parameters. `\"latest\"` (the default) takes each polygon's newest",
                                  "fit this run can use, from any ledger file (`fireSenseUtils::latestSpreadFits()`); a name (e.g. an",
                                  "experiment's) reads that file only. With `doFit` FALSE, a file that is missing or has no rows reads \"latest\"",
                                  "from the production folder, so a run that only reads a fit needs no ledger of its own.")),
    defineParameter("spreadCovariates", "character", "all", NA, NA,
                    paste("`\"all\"` (the default): the spread formula has the covariates (climate, `youngAge`, fuel,",
                          "non-forest). `\"none\"`: the null model, the formula `~ 1` (an intercept and no covariate), the",
                          "baseline that a spread fit with covariates has to beat. `\"climate\"`: the intercept and the spread climate",
                          "variable(s) only. `\"fuel\"`: the intercept and everything else `\"all\"` has: `youngAge`, fuel biomass classes and",
                          "non-forest classes (vegetation state goes with fuel). With `\"none\"`, `\"climate\"` and `\"fuel\"` (arms of an ANOVA",
                          "of spread-fit quality) the covariate tables are still made, so",
                          "everything downstream finds its inputs. `\"fuel\"` has no climate covariate: `fireSense_spreadFit` stops with",
                          "`spreadLink = \"climateOutside\"` or `spreadClimate = \"activation\"`. Needs `spreadIntercept = TRUE`. Ignored if",
                          "`sim$fireSense_spreadFormula` is supplied. A hindcast of a null fit sets it too (`.globals`).")),
    defineParameter("spreadInteractions", "character", character(0), NA, NA,
                    paste("Interaction terms of the spread formula. `character(0)` (the default): none, and the formula",
                          "string is byte-identical to what it was. `\"climate:fuel\"`: one term for each spread climate",
                          "variable and each fuel covariate (`fireSenseUtils::spreadFuelCols()`), e.g.",
                          "`CMD:dom_agb_Pice_mar`, after the main effects; `fireSense_spreadFit` fits each with its own coefficient",
                          "(bounded symmetrically, no sign constraint). Each is the product of the two covariates after each is",
                          "rescaled to 0-1 and centred (0 where `youngAge` cleared the fuel), so each main effect is the slope at the mean of the other covariate,",
                          "(`fireSenseUtils::spreadProbFromIntegerCovs()`), in the fit and in `fireSense_spreadPredict`.",
                          "With `spreadClimateSplit` the climate part is the between-year term: `CMD_yr:fuel`, never `CMD_dev`.",
                          "Needs climate and fuel covariates (`spreadCovariates = \"all\"`). Ignored if `sim$fireSense_spreadFormula` is supplied.",
                          "Needs a `fireSense_spreadFit` and a `fireSense_spreadPredict` that know interactions.")),
    defineParameter("spreadIntercept", "logical", TRUE, NA, NA,
                    paste("If `TRUE`, the spread formula has an intercept (`~ 1 + ...`) and `fireSense_spreadFit` fits",
                          "it, with the covariates centred, so the coefficients describe variation and the intercept",
                          "the level. Covariates are rescaled to 0-1 and so are all >= 0: without an intercept the",
                          "level of the linear predictor is set by the coefficients alone, and a climate coefficient trades off",
                          "against the fuel and non-forest ones (ELF 13.1). `TRUE` is the default; `FALSE` gives `~ 0 + ...`.",
                          "Ignored if `sim$fireSense_spreadFormula` is supplied. Needs a `fireSense_spreadFit` and a",
                          "`fireSense_spreadPredict` that know the intercept.")),
    defineParameter("spreadClimateSplit", "logical", FALSE, NA, NA,
                    paste("`FALSE` (the default): the spread formula has one term for the climate variable, `C`, as always",
                          "(the formula string is unchanged). `TRUE`: it has two, each with its own coefficient: `<C>_yr`, the year's",
                          "median of `C` over the ELF's burnable pixels (the same value for every pixel of a year: the year-to-year",
                          "swings), and `<C>_dev`, `C` minus that median (a pixel's departure from its year's median: the spatial",
                          "gradient within a year). One coefficient for both let the gradient, which is confounded with fuel, set the",
                          "year-to-year slope. The median is taken over the ELF's burnable pixels, not the fire buffers, so",
                          "`fireSense_spreadPredict` computes the same value from a year's climate layer",
                          "(`fireSenseUtils::splitSpreadClimate()`). `CMD*` and `MDC*` terms are bounded below by 0, as before; others",
                          "are not. Ignored if `sim$fireSense_spreadFormula` is supplied. A prediction needs no setting: `fireSense_spreadPredict` reads the terms from the ledger row. A ledger fit that is reused (`doFit` FALSE) keeps its own split, whatever this says.")),
    defineParameter("spreadClimateCurve", "logical", FALSE, NA, NA,
                    paste("`FALSE` (the default): the spread formula is unchanged. `TRUE`: it has an extra term for each spread",
                          "climate variable `C`, `<C>_curve = softplus(C - k, s)` (`fireSenseUtils::softplus()`: smooth, no corner), with its own coefficient, so the climate response",
                          "can steepen above `k` when the coefficient is positive; a negative one flattens the dry side (the sign is free). `k` and `s` are the median and sd of `C`",
                          "can steepen (or flatten) above `k` (dry years); `C` keeps its own term. `k` is the ELF's median of `C`",
                          "over the burnable pixels in all the fit's years, one number for the ELF. It is stored in the ledger row",
                          "(`fireSenseUtils::spreadFitClimateCurveParsTxt`), and `fireSense_spreadPredict` builds the term from it",
                          "(`fireSenseUtils::addClimateCurve()`). With `spreadClimateSplit` the curve is of `C`, the pixel's value,",
                          "beside the `_yr` and `_dev` terms. Ignored if `sim$fireSense_spreadFormula` is supplied. A prediction needs no",
                          "setting: it reads `k` and `s` from the ledger row. A ledger fit that is reused (`doFit` FALSE) keeps its own",
                          "curve terms and their `k` and `s`, whatever this says. Needs a `fireSense_spreadFit` that writes them.")),
    defineParameter("targetFuelClasses", "numeric", 5, 1, 7,
                    "the target number of unique fuel classes when using semi-automated approach"),
    defineParameter("useRasterizedFireForSpread", "logical", FALSE, NA, NA,
                    paste("Use `historicalFireRaster` in place of fire polygons for spread?",
                          "Not currently supported: `TRUE` stops with an error when preparing SpreadFit.")),
    defineParameter("wholeLandscapeSpreadCovariates", "logical", FALSE, NA, NA,
                    paste("If `TRUE`, `fireSense_annualSpreadFitCovariates` and `fireSense_nonAnnualSpreadFitCovariates`",
                          "have every flammable pixel of the study area, not only the fire buffers (same names and columns),",
                          "so that `fireSense_spreadFit` can re-simulate fires cut at a buffer edge at their true size.",
                          "The buffer tables are then not made. `fireBufferedListDT` and the fire objects are unchanged.",
                          "Costs minutes and 0.5-1.5 GB per ELF in the event cache. The parameter is in the",
                          "`prepSpreadFitData` cache key, so that event runs once more after this module version",
                          "even when it is `FALSE`.")),
    defineParameter("whichModulesToPrepare", "character",
                    c("fireSense_ignitionFit", "fireSense_spreadFit"),
                    NA, NA, paste("Which fireSense fit modules to prep? defaults to both. Preparing",
                                  "`fireSense_ignitionFit` prepares its ignition and escape data.")),
    defineParameter(".plots", "character", "screen", NA, NA,
                    paste("Passed to `types` in `Plots()`, e.g. \"screen\" (default), \"png\": the historical fire maps",
                          "of the fit data. `NA` or `NULL`: no plots.")),
    defineParameter(".studyAreaName", "character", NULL, NA, NA,
                    "`studyArea` name used in file names and cache tags; `NULL` derives it from `sim$studyArea`."),
    defineParameter(".useCache", "logical", FALSE, NA, NA,
                    paste("Should this entire module be run with caching activated? This is intended",
                          "for data-type modules, where stochasticity and time are not relevant")),
    defineParameter(".neverCache", "character", c("init", "saveFitTables"), NA, NA,
                    paste("Events that are never cached, whatever `.useCache` says (read by SpaDES.core, 3.2.1.9037 or later):",
                          "`saveFitTables` writes files, which a cache hit would skip.",
                          "`init` asks Google Drive whether the spread-fit ledger already has parameters for this study area, and a cached `init` replays an older answer.")),
    defineParameter(".useCacheArgs", "list",
                    list(dataPrepBuild = list(.cacheExtra = quote(list(
                      LandR::.compareRas, LandR::asInt, LandR::defineFlammable, LandR::isInt,
                      fireSenseUtils::assessFuelClasses, fireSenseUtils::dataYearElement,
                      fireSenseUtils::dataYearFor, fireSenseUtils::fuelClassPrep,
                      fireSenseUtils::lccFlammableShare, fireSenseUtils::makeLandcoverDT,
                      fireSenseUtils::makeTSD, LandR::lastDisturbanceYear, spreadFitPreRun = sim$spreadFitPreRun))),
                         prepIgnitionFitData = list(.cacheExtra = quote(c(
                      list(fireSenseUtils::addCoreFraction, fireSenseUtils::coreFractionByYear, fireSenseUtils::inELFCore,
                           spreadFitPreRun = sim$spreadFitPreRun), fireSenseUtils::escapeFireSetDeps()))),
                         prepEscapeFitData = list(.cacheExtra = quote(c(
                      list(spreadFitPreRun = sim$spreadFitPreRun), fireSenseUtils::escapeFireSetDeps()))),
                         prepSpreadFitFireData = list(.cacheExtra = quote(c(list(
                      fireSenseUtils::bufferToArea, fireSenseUtils::escapedFires, fireSenseUtils::escapeDefinitionOf,
                      fireSenseUtils::fireCauseCodes, fireSenseUtils::modelledFires, fireSenseUtils::prescribedFires,
                      fireSenseUtils::rasterFireBufferDT,
                      fireSenseUtils::rasterFireSpreadPoints, spreadFitPreRun = sim$spreadFitPreRun),
                      fireSenseUtils::harmonizeFireDataDeps(), fireSenseUtils::escapeFireSetDeps()))),
                         prepSpreadFitData = list(.cacheExtra = quote(c(list(
                      fireSenseUtils::addClimateCurve, fireSenseUtils::bufferToArea, fireSenseUtils::chooseDomSecFuelClasses,
                      fireSenseUtils::climateCurvePars, fireSenseUtils::climateTermCols, fireSenseUtils::softplus,
                      fireSenseUtils::climateRasterToDataTable, fireSenseUtils::climateSplitCols, fireSenseUtils::climateSplitRefPixels,
                      fireSenseUtils::dataYearBefore,
                      fireSenseUtils::dataYearElement,
                      fireSenseUtils::dataYearFor, fireSenseUtils::emptySpreadCovariates,
                      fireSenseUtils::escapedFires, fireSenseUtils::escapeDefinitionOf, fireSenseUtils::fireCauseCodes, fireSenseUtils::fireSenseCovariatesCreate, fireSenseUtils::firePixelsByYear,
                      fireSenseUtils::harmonizeFireData, fireSenseUtils::lccFlammableShare,
                      fireSenseUtils::makeMutuallyExclusive, fireSenseUtils::modelledFires, fireSenseUtils::prescribedFires, fireSenseUtils::rasterFireBufferDT,
                      fireSenseUtils::rasterFireSpreadPoints, fireSenseUtils::splitSpreadClimate, fireSenseUtils::spreadFuelCols, fireSenseUtils::stopIfNonForestCannotBeYoung, fireSenseUtils::tsdTable,
                      fireSenseUtils::youngAgeAtYear,
                      spreadFitPreRun = sim$spreadFitPreRun),
                      fireSenseUtils::harmonizeFireDataDeps(), fireSenseUtils::escapeFireSetDeps())))),
                    NA, NA,
                    paste("Extra `reproducible::Cache()` arguments, by event. A cached event's digest covers",
                          "this module's code but not the package functions it calls, so `dataPrepBuild` and",
                          "`prepSpreadFitData` pass those in `.cacheExtra`: a changed function then re-runs the event.",
                          "Every cached event after `init` also keys on `sim$spreadFitPreRun`, evaluated when the event runs:",
                          "`Init()` has by then assigned it (this study area's ledger rows, or `NULL`), so a new fit of",
                          "this study area re-runs the events, while rows of other study areas do not."))
  ),
  inputObjects = bindrows(
    expectsInput("climateVariables", "list", sourceURL = NA,
                 paste("Climate variable definitions for `climateData::prepClimateLayers` (canClimateData). Unless",
                       "supplied, `.inputObjects` builds them from `climateVariablesForFire`. Declared as an input",
                       "because `.inputObjects` sets it: a cached `.inputObjects` restores only declared inputs,",
                       "so without this a cache hit returned no `climateVariables` and canClimateData failed.")),
    expectsInput("climateVariablesForFire", "list", sourceURL = NA,
                 paste("List with elements `ignition` and `spread`, each a character vector of climate variable",
                       "names, with or without underscores (e.g., `CMD_sm` or `CMDsm`). IgnitionFit uses all of",
                       "`ignition`; SpreadFit uses `spread`. Default: `ignition = c('CMD', 'cumMDC', 'CMD_sm', 'CMD_sp')`,",
                       "`spread = 'auto'`: the `spreadClimateCandidates` variable that best separates the study area's worst fire",
                       "years (see `spreadClimateSelection`). Unless supplied, `climateVariables` is built from these.")),
    expectsInput("cohortDatas", "list", sourceURL = NA,
                 paste("List of `cohortData` data.tables, one per `dataYears`, named `year<year>`.",
                       "If not supplied, built by running Biomass_borealDataPrep for each data year.")),
    expectsInput("spreadFirePoints", "list", sourceURL = NA,
                 paste("List of spatial points, one per fire year, named `year<year>`; each point is the ignition",
                       "location of one fire in `firePolys`. The default is the polygon centroids.")),
    expectsInput("spreadFitAdditionalColNames", "character",
                 desc = paste("Names of the ledger (`spreadFitPreRun`) columns to read.",
                              "The default is `fireSenseUtils::spreadFitAdditionalColNamesTxt`.")),
    expectsInput("firePolys", "list", sourceURL = NA,
                 paste("List of fire polygons, one per year in `fireYears`, named `year<year>`.",
                       "The default is the latest NBAC release.")),
    expectsInput("firePolysForAge", "list", sourceURL = NA,
                 paste("List of annual fire polygons used for time since disturbance; as `firePolys`, but",
                       "starting `cutoffForYoungAge` years before the first of `fireYears`.")),
    expectsInput("disturbancePixelsByYear", "list", sourceURL = NA,
                 paste("List named by year of the pixels (of `rasterToMatch`) with a stand-replacing fire or harvest",
                       "that year, from `LandR::prepInputsDisturbanceYear(byYear = TRUE)`. Made when Biomass_borealDataPrep's",
                       "`ageDisturbanceSources` is `\"all\"`; then it replaces `firePolysForAge` and",
                       "`historicalFireRaster` for time since disturbance (`youngAge`), so `youngAge` follows the same",
                       "disturbances as the stand ages.")),
    expectsInput("historicalFireRaster", "SpatRaster",
                 sourceURL = "https://opendata.nfis.org/downloads/forest_change/CA_Forest_Fire_1985-2020.zip",
                 paste("Optional raster of fire year, 1985-2020. If supplied it replaces `firePolysForAge` for time since",
                       "disturbance. Only downloaded when `useRasterizedFireForSpread = TRUE`.")),
    expectsInput("historicalClimateRasters", "list", sourceURL = NA,
                 paste("List of SpatRasters of historical climate, named by climate variable,",
                       "with layers named `year<year>`. Must be supplied, and must cover `fireYears`.")),
    expectsInput("ignitionFirePoints", "SpatVector", sourceURL = NA,
                 paste("Points of annual ignitions, of every fire size, with columns `YEAR` and `SIZE_HA`.",
                       "The default is the fires of the current NFDB release with the `fireCauses` causes, without",
                       "rows that repeat another row's date and location (`dropRepeatedFirePoints()`).")),
    expectsInput("missingLCCgroup", "character", sourceURL = NA,
                 paste("The `nonForestedLCCGroups` name given to forested pixels that are absent from `cohortData`.",
                       "The default is the first name; it is replaced if fuel classes are estimated.")),
    expectsInput("nonForestedLCCGroups", "list",
                 paste("Named list of non-forest land cover classes, e.g. `list(wetland = c(19, 23, 32))`.",
                       "Each group becomes a fuel covariate. The default is one group, `nf`, of every class that is",
                       "neither forested nor non-flammable; it is replaced if fuel classes are estimated.")),
    expectsInput("pixelGroupMaps", "list", sourceURL = NA,
                 "List of `pixelGroupMap` SpatRasters matching `cohortDatas`, named `year<year>`."),
    expectsInput("propFlammables", "list", sourceURL = NA,
                 paste("List of SpatRasters of the proportion of flammable land cover in a pixel, one per `dataYears`.",
                       "Built with `rstLCCs` when that is not supplied.")),
    expectsInput("rasterToMatch", "SpatRaster", sourceURL = NA,
                 "Template raster for `studyArea`. The default is 240 m, from SCANFI land cover."),
    expectsInput("rasterToMatchLarge", "SpatRaster", sourceURL = NA,
                 paste("Optional larger template. If supplied it defines `studyArea_biomassParam`; if not,",
                       "`.inputObjects` sets it to `rasterToMatch` for Biomass_speciesData. Declared as an input",
                       "because `.inputObjects` sets it (a cached `.inputObjects` restores only declared inputs).")),
    expectsInput("rasterToMatchLargeELF", "SpatRaster", sourceURL = NA,
                 paste("Optional. `fireSense_ELFs`' raster of the ELF's core (value `fireSenseUtils::fireSenseELFCoreValue`,",
                       "2) and buffer (1). The spread fit is fitted to the fires that start in the core, and the ignition",
                       "and escape models to the core's ignitions; the buffer only removes edge effects. Without it every",
                       "fire and ignition is in the core.")),
    expectsInput("rasterToMatch_biomassParam", "SpatRaster", sourceURL = NA,
                 "Template raster for `studyArea_biomassParam`, passed to Biomass_borealDataPrep. Expected to ",
                 "cover at least `rasterToMatch` (formerly `rasterToMatchLarge`)."),
    expectsInput("rstLCCs", "list", sourceURL = NA,
                 paste("List of land cover SpatRasters, one per `dataYears`, named `year<year>`, on",
                       "`rasterToMatch_biomassParam`. The default is from `fireSenseUtils::makeFireSenseLCC`.")),
    expectsInput(".ELFind", "character", sourceURL = NA,
                 "The ELF this run is for (`fireSenseUtils::polygonIDTxt` in the SpreadFit ledger), set by `fireSense_ELFs`;",
                 " its row's species colours win when ledger rows disagree. Optional."),
    expectsInput("sppEquiv", "data.table", sourceURL = NA,
                 "Table of LandR species equivalencies. The default is from `LandR::speciesInStudyArea`."),
    expectsInput("standAgeMaps", "list", sourceURL = NA,
                 "List of stand age SpatRasters, one per `dataYears`, named `year<year>`;",
                 " used to create `cohortDatas` and time since disturbance."),
    expectsInput("spreadFirePolys", "list", sourceURL = NA,
                  "Not needed from the user: `firePolys` in the CRS of `rasterToMatch`, declared as an input",
                  " because a later event modifies it."),
    expectsInput("studyArea", "SpatVector", sourceURL = NA,
                 "Study area for all data. Should be buffered to limit edge effects on fire spread."),
    expectsInput("studyArea_biomassParam", "SpatVector", sourceURL = NA,
                 "study area passed to Biomass_borealDataPrep for vegetation calibration")
  ),
  outputObjects = bindrows(
    createsOutput("climateVariablesForFire", "list",
                  paste("As the input. If previous SpreadFits exist, `spread` becomes the climate variables",
                        "of all of them (prediction blends neighbour ELFs) plus this ELF's own, and they are added",
                        "to `ignition`. The spread formula has only this ELF's own (see `doFit`)."),
                  events = c(".inputObjects", "init", "prepSpreadFitData")),
    createsOutput("spreadFitPreRun", "data.frame",
                  desc = paste("Ledger rows of previous SpreadFit results that overlap `studyArea`, from `CacheGeo`:",
                               "a geometry column (convert with `sf::st_as_sf`), plus `polygonID` and the columns in",
                               "`spreadFitAdditionalColNames`. `NULL` if there is no previous fit. `Init()` always assigns it",
                               "(`fireSense_ELFs` may have put the whole ledger there before). It is not an input: as one,",
                               "it would be in the `.inputObjects` cache key and any ELF's new fit would redo the data",
                               "preparation. The cached events after `init` key on it through `.useCacheArgs`, so a",
                               "cached event cannot restore an old row over the one `Init()` just read."),
                  events = "init"),
    createsOutput("studyAreaWithSpreadParams", "sf",
                  desc = "Same as `spreadFitPreRun`; not created if there is no previous fit.",
                  events = "init"),
    createsOutput("sppColorVect", "character",
                  desc = "Named vector of hex colours, one per species. ",
                  "Only created if a previous SpreadFit exists, from the `sppEquiv` stored with it.",
                  events = "init"),
    createsOutput("sppNameVector", "character",
                 desc = paste("Sorted species names (`sppEquivCol`) from the `sppEquiv` stored with a previous SpreadFit;",
                              "only created if one exists."),
                  events = "init"),
    createsOutput("spreadClimateSelection", "data.table",
                  paste("With `climateVariablesForFire$spread = 'auto'`: each candidate's AUC for separating the",
                        "worst quarter of fire years (by area burned), its Spearman correlation, and which was chosen."),
                  events = "prepSpreadFitData"),
    createsOutput("climateVariables", "list",
                  paste("Climate variable definitions, as used by `climateData::prepClimateLayers` (canClimateData).",
                        "Unless supplied, built from `climateVariablesForFire` (and, when `spread` is \"auto\", `spreadClimateCandidates`)",
                        "for `fireYears` (and canClimateData's `projectedClimateYears`, if any). If a previous SpreadFit exists, the",
                        "variables of that fit are added."),
                  events = c(".inputObjects", "init")),
    createsOutput("fireBufferedListDT", "list",
                  paste("list of data.tables with fire id, `pixelID`, and buffer status, of the fires the spread",
                        "model is fitted to: those that start in the core with at least `minBurnableFireSizeHa` on burnable pixels."),
                  events = c("prepSpreadFitFireData", "prepSpreadFitData")),
    createsOutput("fuelClassTable", "data.table",
                  "Fuel class assigned to each tree species; only created if fuel classes are estimated.",
                  events = "dataPrepBuild"),
    createsOutput("spreadFirePolys", "list",
                  "List of annual fire polygons of the escaped fires, core and buffer start, matched to their harmonized start points (`escapeFireSet`); `spreadFirePoints` and `fireBufferedListDT` have the core-start fires only.",
                  events = c("dataPrepBuild", "prepSpreadFitFireData", "prepSpreadFitData")),
    createsOutput("fireSense_annualSpreadFitCovariates", "list",
                  "List of data.tables, one per fire year, of `pixelID` and the spread climate covariates in the fire buffers (every flammable pixel with `wholeLandscapeSpreadCovariates`).",
                  events = "prepSpreadFitData"),
    createsOutput("climateCurvePars", "list",
                  paste("With `spreadClimateCurve`, `k` and `s` of each spread climate variable's curve term (`fireSenseUtils::climateCurvePars()`),",
                        "which `fireSense_spreadFit` stores in the ledger row; `NULL` without curve terms."),
                  events = "prepSpreadFitData"),
    createsOutput("fireSense_escapeCovariates", "data.table",
                  "ignition covariates with added column of escapes",
                  events = "prepEscapeFitData"),
    createsOutput("nonEscapedFireSizesHa", "numeric",
                  paste("Sizes (ha) of this study area's natural-cause fires (`ignitionFirePoints`) below",
                        "`escapeSizeHa`, for giving a forecast's non-escaped ignitions a size."),
                  events = "init"),
    createsOutput("fireSense_escapeFormula", "character",
                  "formula for escape, using fuel classes and landcover, as character",
                  events = "prepEscapeFitData"),
    createsOutput("fireSense_ignitionCovariates", "data.table",
                  paste("table of aggregated ignition covariates with annual ignitions: one row per coarse pixel",
                        "(`igAggFactor`) and year, with `pixelID`, `year`, `ignitions` (those that start in the core of",
                        "`rasterToMatchLargeELF`), the covariates, and `coreFraction`, the share of the pixel's flammable",
                        "cells that are in the core (1 inside the core, 0 in the buffer, fractional at the edge).",
                        "`coreFraction` is an exposure, not a covariate: fireSense_ignitionFit weights the pixel by it."),
                  events = "prepIgnitionFitData"),
    createsOutput("fireSense_nonAnnualSpreadFitCovariates", "list",
                  "List of data.tables, one per `dataYears`, of `pixelID` and the fuel covariates in the fire buffers (every flammable pixel with `wholeLandscapeSpreadCovariates`).",
                  events = "prepSpreadFitData"),
    createsOutput("fireSense_spreadFormula", "character",
                  "formula for spread, using climate and vegetation covariates, as character",
                  events = "prepSpreadFitData"),
    createsOutput("fuelClassRoles", "list",
                  paste("Only when `fuelCovariates = \"domSecWetland\"`: `list(domClass =, secClass =)`,",
                        "the fuel classes chosen once for this ELF by `fireSenseUtils::chooseDomSecFuelClasses()`.",
                        "Both `NA` with `fuelCovariates = \"species\"` or when the ELF has no tree fuel class."),
                  events = "prepSpreadFitData"),
    createsOutput("ignitionFirePoints", "SpatVector",
                  paste("The input, in the CRS of `rasterToMatch` and clipped to `studyArea`; `prepIgnitionFitData` makes it",
                        "the core's ignition points (`fireSenseUtils::escapeIgnitionPoints()`) with column `escaped`:",
                        "the points of buffer-start fires are left out and each core-start escape polygon that no point",
                        "matches adds one at its start."),
                  events = c(".inputObjects", "dataPrepBuild", "prepIgnitionFitData")),
    createsOutput("ignitionFitRTM", "SpatRaster",
                  paste("Template raster with the resolution and extent of `fireSense_ignitionCovariates`.",
                        "Attributes: `nonNAs`, the number of rows in that table, and `meanForestB`,",
                        "the mean forest biomass per pixel."),
                  events = "prepIgnitionFitData"),
    createsOutput("landcoverDTs", "list",
                  "List of data.tables, one per `dataYears`, of `pixelID` and a 0/1 column per non-forest group, for flammable pixels.",
                  events = "dataPrepBuild"),
    createsOutput("lightningMaps", "SpatRaster",
                  paste("A 4-layer SpatRaster of lightning: lightningDays, lightningDensity, positiveCG, lightningMaxDensity"),
                  events = "prepIgnitionFitData"),
    createsOutput("missingLCCgroup", "character",
                  "As the input, or the estimated group if fuel classes are estimated.",
                  events = c(".inputObjects", "init", "dataPrepBuild")),
    createsOutput("nonForestedLCCGroups", "list",
                  "As the input, or the estimated groups if fuel classes are estimated.",
                  events = c(".inputObjects", "init", "dataPrepBuild")),
    createsOutput("nonForest_timeSinceDisturbances", "list",
                  paste("List of SpatRasters, one per `dataYears`, of years since disturbance in flammable pixels,",
                        "forested or not."),
                  events = "dataPrepBuild"),
    createsOutput("rstLCCs", "list",
                  "The input, on `rasterToMatch`.",
                  events = c(".inputObjects", "dataPrepBuild")),
    createsOutput("flammableRTMs", "list", "List of binary SpatRasters of flammable land cover on `rasterToMatch`, one per `dataYears`.",
                  events = "dataPrepBuild"),
    createsOutput("sppEquiv", "data.table", "sppEquiv table potentially modified with new or overwritten fuel class",
                  events = c(".inputObjects", "init", "dataPrepBuild")),
    createsOutput("spreadFirePoints", "list",
                  paste("List of ignition points, one per fire year, for the fires larger than one pixel that start in the core,",
                        "harmonized with `spreadFirePolys`. Column `fireSenseUtils::burnableHaTxt` is each fire's",
                        "burned area (ha) on burnable pixels, the spread fit's target size."),
                  events = c(".inputObjects", "prepSpreadFitFireData", "prepSpreadFitData")),
    
    createsOutput("escapeFireSet", "SpatVector",
                  paste("The start of every escaped fire (`escapeSizeHa`, `fireCauses`), core and buffer, from",
                        "`fireSenseUtils::escapeFireSet()` with `spreadFirePoints` as starts: `YEAR`, the fire ID,",
                        "`polyHa`, `burnableHa`, `pixelID` and `core`. Only `core` fires are in `spreadFirePoints` and",
                        "`fireBufferedListDT`; `spreadFirePolys` keeps all, so the ignition and escape data can leave out",
                        "the NFDB points of buffer-start fires."),
                  events = c("prepSpreadFitFireData", "prepSpreadFitData")),
    createsOutput("fireSense_spreadFitCorePixels", "integer",
                  paste("`pixelID`s (cells of `rasterToMatch`) in the ELF's core, where `rasterToMatchLargeELF` is",
                        "`fireSenseUtils::fireSenseELFCoreValue`; every pixel without `rasterToMatchLargeELF`. The spread",
                        "fit scores area burned on these."),
                  events = "prepSpreadFitData"),

    # For fireSense_**Predict modules
    createsOutput("propFlammable", "SpatRaster",
                 "Last element of `propFlammables`.",
                  events = "dataPrepBuild"),
    createsOutput("standAgeMap", "SpatRaster",
                  "The element of `standAgeMaps` for Biomass_borealDataPrep's `dataYear` (see `vegStartYearName()`).",
                  events = "dataPrepBuild"),
    createsOutput("rstLCC_RTM", "SpatRaster",
                  paste0("Last element of the output `rstLCCs`, i.e., on `rasterToMatch`."),
                  events = "dataPrepBuild"),
    createsOutput("rstLCC", "SpatRaster",
                  paste0("The element of the input `rstLCCs` for Biomass_borealDataPrep's `dataYear` (see ",
                         "`vegStartYearName()`), on `rasterToMatch_biomassParam`."),
                  events = "dataPrepBuild"),
    createsOutput("flammableRTM", "SpatRaster", "Last element of `flammableRTMs`.",
                  events = "dataPrepBuild"),
    createsOutput("landcoverDT", "data.table",
                  "Last element of `landcoverDTs`.",
                  events = "dataPrepBuild"),
    createsOutput("nonForest_timeSinceDisturbance", "SpatRaster", 
                  "Last element of `nonForest_timeSinceDisturbances`.",
                  events = "dataPrepBuild")
    
  )
))

#' Event dispatcher
#'
#' @param sim a `simList`.
#' @param eventTime current simulation time.
#' @param eventType character, the event to run.
#' @return the `simList`, invisibly.
doEvent.fireSense_dataPrepFit = function(sim, eventTime, eventType) {
  switch(
    eventType,
    init = {
      ## schedule future event(s)
      for (ev in prepEventsToSchedule(P(sim)$whichModulesToPrepare, fitPrepNeeded(sim), fitPrepNeeded(sim, "fireSense_ignitionFit")))
        sim <- scheduleEvent(sim, start(sim), "fireSense_dataPrepFit", ev, eventPriority = 1)

      for (ev in saveFitTablesEvents(P(sim)$saveFitTables))
        sim <- scheduleEvent(sim, start(sim), "fireSense_dataPrepFit", ev, eventPriority = 2)  # after the prep events (1)

      sim <- Init(sim)
      ## Priority 0 runs dataPrepBuild straight after this event and ahead of every other module's
      ## init (those are at .first(), i.e. 1).
      sim <- scheduleEvent(sim, start(sim), "fireSense_dataPrepFit", "dataPrepBuild", eventPriority = 0)

      sim <- scheduleEvent(sim, end(sim), "fireSense_dataPrepFit", "plotAndMessage", eventPriority = 9)
      sim <- scheduleEvent(sim, start(sim), "fireSense_dataPrepFit", "cleanUp", eventPriority = 10)
    },
    dataPrepBuild = {
      sim <- dataPrepBuild(sim)
    },
    prepIgnitionFitData = {
      sim <- prepare_IgnitionFit(sim)
    },
    prepEscapeFitData = {
      sim <- prepare_EscapeFit(sim)
    },
    prepSpreadFitData = {
      sim <- prepare_SpreadFit(sim)
    },
    saveFitTables = {
      sim <- saveFitTables(sim)
    },
    prepSpreadFitFireData = {
      sim <- prepare_SpreadFitFires(sim)
    },
    plotAndMessage = {
      sim <- plotAndMessage(sim)
    },
    cleanUp = {
      sim <- cleanUpMod(sim)
    },
    warning(paste("Undefined event type: \"", current(sim)[1, "eventType", with = FALSE],
                  "\' in module \'", current(sim)[1, "moduleName", with = FALSE], "\'", sep = ""))
  )
  return(invisible(sim))
}

#' Look for a previous SpreadFit for this study area
#'
#' Reads the SpreadFit ledger with `CacheGeo`. If it has rows for `sim$studyArea`, sets the species,
#' fuel and climate variable objects to those of that fit. Not cacheable: it asks Google Drive.
#'
#' @param sim a `simList`.
#' @return the `simList`, invisibly, with `mod$haveSpreadFit` and `mod$userSuppliedFuelObjs` set.
Init <- function(sim) {

  ## the escape definition (size and causes) must be the one the other modules (e.g. fireSense_summary) use
  fireSenseUtils::escapeDefinitionOf(sim)

  checkSpreadCovariates(Par$spreadCovariates, Par$spreadIntercept)
  checkSpreadInteractions(Par$spreadInteractions, Par$spreadCovariates)

  sim$nonEscapedFireSizesHa <- nonEscapedFireSizes(sim$ignitionFirePoints, Par$escapeSizeHa)

  sa <- sim$studyArea
  if (inherits(sa, "SpatVector")) sa <- st_as_sf(sa)
  
  prepInputsFSURL <- SpaDES.core::paramCheckOtherMods(sim, "spreadFitGoogleDriveFolder")
  ## A held-out fold is fitted without the ledger: leave `spreadFitPreRun` NULL (no fit).
  heldOutFold <- SpaDES.core::paramCheckOtherMods(sim, "heldOutFold")
  if (!isTRUE(is.na(heldOutFold)) && !(length(heldOutFold) == 1L && heldOutFold %in% 1:2))
    stop("fireSense_dataPrepFit: parameter 'heldOutFold' must be NA, 1L or 2L; got: ",
         paste(format(heldOutFold), collapse = ", "))
  doFit <- fireSenseUtils::moduleDoFit(Par, SpaDES.core::currentModule(sim))
  sim$spreadFitPreRun <- if (isTRUE(is.na(heldOutFold))) {
    readFitLedger("spread", Par$spreadFitFilename, Par$spreadFitGoogleDriveFolder,
                  domain = sa, destinationPath = inputPath(sim), doFit = doFit,
                  escapeDefinition = fireSenseUtils::escapeDefinitionOf(sim))
  }
  mod$haveSpreadFit <- is(sim$spreadFitPreRun, "sf") || is(sim$spreadFitPreRun, "data.frame")
  ## the year Biomass_borealDataPrep builds the simulation's starting vegetation for; set here, not in the
  ## cached dataPrepBuild, so that event's cache key (which covers mod$ but not other modules' parameters) sees it
  mod$vegStartYear <- params(sim)$Biomass_borealDataPrep$dataYear
  ## doFit FALSE (the default) never fits: without a ledger fit for this ELF, stop now, before hours of data
  ## preparation for a fit that fireSense_spreadFit would refuse. A held-out fold fits without the ledger.
  ## Over a studyArea_fireSense, `.ELFind` names several ELFs (fireSense_ELFs), and each needs its fit.
  if (isTRUE(is.na(heldOutFold))) {
    ids <- as.character(sim$.ELFind)
    fireSenseUtils::mustFit(doFit,
                            mod$haveSpreadFit && length(ids) > 0L && !anyNA(ids) &&
                              all(ids %in% as.character(sim$spreadFitPreRun[[fireSenseUtils::polygonIDTxt]])),
                            paste(ids, collapse = ", "))
  }
  if (mod$haveSpreadFit) {
    sim$studyAreaWithSpreadParams <- sim$spreadFitPreRun

    # Append the ones needed in FireSense_spreadFit to whatever was supplied by user
    if (is.null(sim$climateVariables)) {
      stop("You need to provide sim$climateVariables; perhaps try adding the PredictiveEcology/canClimateData module")
    }
    outs2 <- fireSenseUtils::spreadFitLedgerInputs(sim$spreadFitPreRun, sppEquivCol = Par$sppEquivCol,
                                                   fuelClassCol = P(sim)$fuelClassCol, studyArea = sim$studyArea,
                                                   colNames = sim$spreadFitAdditionalColNames)
    ledgerLists <- fireSenseUtils::spreadFitLedgerInputLists(outs2)

    # Ok. With the multi-ELF reality, many objects must become lists --> the names of objects will become plural if we need them    
    keepCols <- setdiff(colnames(outs2[[1]]$sppEquiv), P(sim)$fuelClassCol)

    ## The single-ELF objects (sppEquiv, sppNameVector, colours, non-forest groups) are this run's own
    ## ELF's (ELFs': over a studyArea_fireSense, `.ELFind` names several). The ledger also holds neighbour ELFs'
    ## rows; without an own row (non-ELF run) use them all.
    ledgerIDs <- sim$spreadFitPreRun[[fireSenseUtils::polygonIDTxt]]
    ownRow <- ownLedgerRow(sim$.ELFind, ledgerIDs)
    ownRows <- which(as.character(ledgerIDs) %in% as.character(sim$.ELFind))
    if (!length(ownRows)) ownRows <- seq_along(outs2)
    outsOwn <- outs2[ownRows]

    # sppEquiv
    sim$sppEquiv <- Map(o = outsOwn, function(o) o[["sppEquiv"]]) |>
      rbindlist(use.names = TRUE) |> 
      unique(by = keepCols) |> 
      setorderv(Par$sppEquivCol)
    for (nm in names(ledgerLists)) sim[[nm]] <- ledgerLists[[nm]]
    for (ind in seq_len(NROW(sim$spreadFitPreRun$sppEquiv))) {
      if (!isTRUE(all.equal(sim$spreadFitPreRun$sppEquiv[[ind]], sim$sppEquivs[[ind]], check.attributes = FALSE)  )) {
        sim$spreadFitPreRun$sppEquiv[[ind]] <- sim$sppEquivs[[ind]]
      }
    }
    
    # sppNameVector # not used in FS modules
    sim$sppNameVector <- Map(o = outsOwn, function(o) o[["sppNameVector"]]) |> 
      unlist() |> 
      unique() |> 
      sort()
    
    # sppColourVector: one colour per species, the own ELF's row first
    sim$sppColorVect <- mergeSppColorVects(sim$sppColorVects[ownRows], sim$.ELFind,
                                           ledgerIDs[ownRows])
    
    ## This run still builds the ignition and escape covariates (dataPrepBuild) from nonForestedLCCGroups
    ## and missingLCCgroup, and fireSense_dataPrepPredict builds the prediction covariates from the ELF's
    ## groups in the lists above. With one ELF, fit with those groups too, not the module default (`nf`).
    if (length(ownRows) == 1L && length(sim$nonForestedLCCGroupsList[[ownRows]])) {
      sim$nonForestedLCCGroups <- sim$nonForestedLCCGroupsList[[ownRows]]
      sim$missingLCCgroup <- sim$missingLCCgroupList[[ownRows]]
    }
    
    ## Each ELF's fit names its own spread climate variable(s): with spread = "auto" two ELFs can
    ## differ. Prepare the union, which prediction needs as it blends neighbour ELFs. Variables already
    ## being prepared keep their definition (and years); only missing ones are added, like the rest.
    fitClimVars <- spreadFitClimateVariables(outs2)
    sim$climateVariables <- addFitClimateVariables(sim$climateVariables, fitClimVars,
                                                   historicalYears = P(sim)$fireYears,
                                                   projectedYears = canClimateProjectedYears(sim))
    ## This ELF's spread formula takes only its own variable(s): those of its ledger fit when that fit is
    ## reused, otherwise the requested ones ("auto" chooses in dataPrepBuild). Not the union: a neighbour's
    ## CMDsm beside this ELF's CMD gave 6.2.2 two near-collinear terms (2026-10-21).
    reuseOwnFit <- !is.na(ownRow) && !isTRUE(doFit)
    mod$spreadFormulaClimate <- if (reuseOwnFit) outs2[[ownRow]][["theseClimVarsNoUnderscore"]] else
      sim$climateVariablesForFire[["spread"]]
    ## a reused fit keeps its split (or not): the formula follows the ledger row's coefficient names, not `spreadClimateSplit`
    mod$spreadClimateSplit <- if (reuseOwnFit)
      any(fireSenseUtils::isClimateSplitCol(colnames(sim$spreadFitPreRun$params[[ownRow]])))
    ## a reused fit keeps its curve terms, and the `k` and `s` it was fitted with
    mod$spreadClimateCurve <- if (reuseOwnFit)
      any(fireSenseUtils::isClimateTermCol(colnames(sim$spreadFitPreRun$params[[ownRow]]), fireSenseUtils::climateCurveSuffix))
    mod$climateCurvePars <- if (isTRUE(mod$spreadClimateCurve))
      fireSenseUtils::ledgerClimateCurvePars(sim$spreadFitPreRun, ownRow)
    ## spread: the union, for prediction; ignition (xgboost) can use every one of them
    sim$climateVariablesForFire <- addFitClimateVariablesForFire(sim$climateVariablesForFire, fitClimVars)
  
  }
  
  ## dataPrepBuild is cached. Its digest covers expected inputs, this module's functions and
  ## mod$ contents, but not sim$.userSuppliedObjNames, so record what it needs from that here.
  fuelObjs <- c("nonForestedLCCGroups", "fuelClassTable")
  mod$userSuppliedFuelObjs <- stats::setNames(fuelObjs %in% sim$.userSuppliedObjNames, fuelObjs)
  return(invisible(sim))
}

#' Build land cover, flammability, fuel class and time-since-disturbance objects
#'
#' The expensive, cacheable part of initialization, as its own event. Runs whether or not a
#' previous SpreadFit exists; `mod$haveSpreadFit`, set by `Init()`, decides whether fuel classes
#' are assessed, and is in the event's digest.
#'
#' @param sim a `simList`.
#' @return the `simList`, invisibly.
dataPrepBuild <- function(sim) {
  sim$sppEquiv <- copy(sim$sppEquiv) # `:= NULL` below must not alter the user's table

  #because BBDP wants objects potentially larger than studyArea,
  #crop rstLCC and standAgeMap to create smaller objects before their derived objects
  # (landcoverDT/flammableMap and nonForest_timeSinceDisturbance, respectively).
  # This is at rasterToMatch_biomassParam which is needed by Biomass_borealDataPrep
  ## Biomass_borealDataPrep reads rstLCC and standAgeMap for its own dataYear (see vegStartYearName())
  vegYear <- vegStartYearName(sim$rstLCCs, mod$vegStartYear)
  sim$rstLCC <- sim$rstLCCs[[vegYear]]
  
  objs <- sim$rstLCCs
  if (!LandR::.compareRas(sim$rasterToMatch, sim$rasterToMatch_biomassParam, stopOnError = FALSE)) {
    objs2 <- lapply(sim$rstLCCs, function(x) {
      postProcess(x, to = sim$rasterToMatch, method = "near")})
    objs <- objs2
  }
  if (!all(vapply(objs, isInt, logical(1)))) {
    objs <- Map(obj = objs, function(obj) LandR::asInt(obj))
  }
  # This makes rstLCCs same as sim$rasterToMatch instead of rasterToMatch_biomassParam
  sim$rstLCCs <- objs
  
  sim$flammableRTMs <- Map(dy = mod$dyChars, function(dy) {
    defineFlammable(sim$rstLCCs[[dy]],
                    nonFlammClasses = P(sim)$nonflammableLCC,
                    to = sim$rasterToMatch)
  })
  # recover the factors; the defineFlammable needed it to be integer; so this is after that
  sim$rstLCCs <- Map(r = sim$rstLCCs, function(r) {
    levels(r) <- terra::cats(sim$rstLCC)
    r
  })
  
  digFlammableRTMs <- .robustDigest(sim$flammableRTMs)

  # Create the "objects for prediction cases
  #this object is still at biomassParam size
  sim$standAgeMap <- sim$standAgeMaps[[vegYear]]
  sim$propFlammable <- tail(sim$propFlammables, 1)[[1]]
  
  # This is now RTM
  sim$rstLCC_RTM <- tail(sim$rstLCCs, 1)[[1]]
  sim$flammableRTM <- tail(sim$flammableRTMs, 1)[[1]]
  sim$landcoverDT <- tail(sim$landcoverDTs, 1)[[1]]
  
  ## ensure studyArea consists of a single polygon
  mod$studyAreaUnion <- if (is(sim$studyArea, "sf")) {
    sf::st_union(sim$studyArea)
  } else if (is(sim$studyArea, "SpatVector")) {
    terra::aggregate(sim$studyArea)
  } else {
    stop("studyArea must be either an sf or SpatVector object")
  }

  if (!terra::same.crs(mod$studyAreaUnion, sim$rasterToMatch)) {
    mod$studyAreaUnion <- projectTo(mod$studyAreaUnion, terra::crs(sim$rasterToMatch))
  }

  sim$ignitionFirePoints <- clipPointsToStudyArea(sim$ignitionFirePoints, mod$studyAreaUnion)

  ## possible, if user-supplied
  if (!terra::same.crs(sim$firePolys[[1]], sim$rasterToMatch)) {
    sim$spreadFirePolys <- Map(fp = sim$firePolys,
                               function(fp)
                                 projectTo(fp, st_crs(sim$rasterToMatch))) |>
      Cache(.functionName = "projectTo_for_firePolys")
  } else {
    sim$spreadFirePolys <- sim$firePolys
  }

  fires <- Reduce(rbind, sim$spreadFirePolys)
  #this must ensure landcover overrides species - it does not currently

  fuelObjs <- names(mod$userSuppliedFuelObjs)
  userSupplied <- unname(mod$userSuppliedFuelObjs)
  sppFCSupplied <- LandR::sppEquivalencies_CA[sim$sppEquiv, on = "LandR"]
  userSuppliedFC <- sppFCSupplied[, FuelClass == i.FuelClass]

  # Determine whether user has supplied their own FuelClass col in sppEquiv; their own nonForestedLCCGroups,
  #  their own fuelClassTable. If so, then don't estimate them here.
  needToEstimateFuelClasses <- P(sim)$estimateFuelClasses && all(userSupplied %in% FALSE) && all(userSuppliedFC %in% TRUE)

  ageGroups <- yearGroups(mod$dys, Par$fireYears)

  digRstLCC <- .robustDigest(sim$rstLCCs)
  digRTMs <- .robustDigest(sim$pixelGroupMaps)
  if (!mod$haveSpreadFit) {
    landscape <- Map(f = fuelClassPrep,
                     pixelGroupMap = sim$pixelGroupMaps,
                     cohortData = sim$cohortDatas,
                     rstLCC = sim$rstLCCs,
                     yearRange = ageGroups,
                     MoreArgs = list(nonflammableLCC = P(sim)$nonflammableLCC,
                                     fires = fires,
                                     nonforestLCC = sim$nonForestedLCCGroups)) |>
      Cache(.functionName = "fuelClassPrep", userTags = c("fireSenseDataPrepFit", "fuelClassPrep"),
            omitArgs = c("pixelGroupMap", "rstLCC"), .cacheExtra = list(digRTMs, digRstLCC))

    # Combine landscapes and finalize data
    landscape <- rbindlist(landscape)
    landscape <- landscape[, .(cell, speciesCode, lcc, B, totalBiomass, burned, year)]

    nonforestLCC <- unlist(sim$nonForestedLCCGroups) #unlist for backwards compatibility

    #set up plots
    speciesGG_DF <- landscape[!is.na(B), .(percentBurn = sum(burned)/.N * 100), .(speciesCode)]
    lccGG_DF <- landscape[is.na(B)]
    lccGG_DF[!lcc %in% nonforestLCC, newLCC := paste("not LandR forest", lcc)]
    lccGG_DF[is.na(newLCC), newLCC := lcc]
    lccGG_DF <- lccGG_DF[, .(percentBurn = sum(burned)/.N * 100), .(newLCC)]

    #TODO: add this to a Plots call?
    #It is a bar plot of the percent burned of each species and lcc

    if (needToEstimateFuelClasses) {

      fuelClassObjects <- assessFuelClasses(landscape = landscape,
                                            fuelCol = P(sim)$fuelClassCol,
                                            sppEquiv = sim$sppEquiv,
                                            sppEquivCol = P(sim)$sppEquivCol,
                                            targetFuelClasses = P(sim)$targetFuelClasses,
                                            nonforestLCC = nonforestLCC,
                                            lccShare = lccShareForYear(sim, fitDecisionYear(sim)),
                                            minCovariateProp = P(sim)$minCovariateProp) |>
        Cache(userTags = c("assessFuelClasses", P(sim)$fuelClassCol))

      # sppEquiv
      temp <- fuelClassObjects$modSppEquiv[, .(species, assignedFuelClass)]
      setnames(temp, c(P(sim)$sppEquivCol, P(sim)$fuelClassCol))
      sim$missingLCCgroup <- fuelClassObjects$missingLCCgroup

      sim$fuelClassTable <- fuelClassObjects$modSppEquiv
      sim$nonForestedLCCGroups <- fuelClassObjects$nonForestedLCCGroups
      message("Estimated fuel classes for this study area:")
      messageDF(sim$fuelClassTable)
      sim$sppEquiv <- setSppEquivFuelClass(sim$sppEquiv, temp, P(sim)$sppEquivCol, P(sim)$fuelClassCol)
    } else {
      us <- if (any(userSupplied %in% TRUE)) {
        paste(fuelObjs[userSupplied], collapse = ", ")
      } else {
        ""
      }
      usFC <- if (any(userSuppliedFC %in% TRUE)) {
        paste0("custom ", Par$fuelClassCol, " column in `sppEquiv`")
      } else {
        ""
      }
      message("User has supplied ", if (nzchar(us)) us, if (nzchar(usFC)) usFC, "; ",
              "Not running `assessFuelClasses` to determine nonforest fuel classes. Using:")
      print(sim$nonForestedLCCGroups)
    }
  } else {
    message("User is using pre-estimated SpreadFit parameters",
            "Not running `assessFuelClasses` to determine nonforest fuel classes. Using:")
    print(sim$nonForestedLCCGroupsList)
  }
  
  #make this object small (used by the landcoverDT and time-since-disturbance steps)
  standAgeMaps <- lapply(sim$standAgeMaps, reproducible::postProcess, to = sim$rasterToMatch)

  # One landcover table per year for THIS study area, keyed by pixelID only. A fit is
  # always single-ELF: it uses the fuel objects assessed or supplied above
  # (nonForestedLCCGroups, missingLCCgroup), never ledger geometry.
  sim$landcoverDTs <- Map(dy = names(sim$rstLCCs), function(dy) {
    ll <- makeLandcoverDT(rstLCC = sim$rstLCCs[[dy]],
                          flammableRTM = sim$flammableRTMs[[dy]],
                          forestedLCC = P(sim)$forestedLCC,
                          nonForestedLCCGroups = sim$nonForestedLCCGroups)
    correctMissingLCC(ll, sim[["pixelGroupMaps"]][[dy]], sim$missingLCCgroup)
  }) |>
    Cache(.functionName = "makeLandcoverDT",
          .cacheExtra = list(rstLCC = digRstLCC, flammableRTM = digFlammableRTMs,
                             rasterToMatchs = digRTMs,
                             sim$missingLCCgroup, P(sim)$forestedLCC, sim$nonForestedLCCGroups))

  ## TODO: this object is used to track annual youngAge of all pixels, forested or not
  ## so "nonForest" is a poor choice of name. It should not have values for non-flammable pixels.
  
  sim$nonForest_timeSinceDisturbances <- Map(dy = mod$dyChars, dyNum = mod$dys, function(dy, dyNum) {
    tsd <- makeTSD(
      year = dyNum,
      fireRaster = disturbanceYearRaster(sim, dyNum), ## can be NULL
      firePolys = sim$firePolysForAge,
      standAgeMap = standAgeMaps[[dy]],
      lcc = sim$landcoverDTs[[dy]],
      cutoffForYoungAge = P(sim)$cutoffForYoungAge
    )
    tsd[sim$flammableRTMs[[dy]][] == 0] <- NA
    tsd
  })

  ## The fuel covariates are not prepared here: they need each fire year's youngAge, which
  ## prepare_SpreadFit() and prepare_IgnitionFit() resolve from these data-year time-since-disturbance
  ## maps (fireSenseUtils::youngAgeAtYear()) and the fires since.

  # Create the "objects for prediction cases
  sim$flammableRTM <- tail(sim$flammableRTMs, 1)[[1]]
  sim$landcoverDT <- tail(sim$landcoverDTs, 1)[[1]]
  sim$nonForest_timeSinceDisturbance <- tail(sim$nonForest_timeSinceDisturbances, 1)[[1]]
  return(invisible(sim))
}


#' Prepare the fire data for fireSense_spreadFit
#'
#' The fire half of `prepare_SpreadFit()`: the fire polygons and start points, `fireBufferedListDT` and
#' `escapeFireSet`, which the ignition and escape data also need. A job that only predicts
#' (`skipUnusedFitPrep`) runs only this, so those objects are what a full run makes. Sets `mod$allYears`.
#'
#' @param sim a `simList`.
#' @return the `simList`, invisibly, with `fireBufferedListDT`, `spreadFirePoints`, `spreadFirePolys` and
#'   `escapeFireSet`.
prepare_SpreadFitFires <- function(sim) {
  mod$allYears <- fitYearNames(Par) # it runs before prepare_IgnitionFit, which set them
  ## sim$fireBufferedListDT is made in these functions
  if (P(sim)$useRasterizedFireForSpread) {
    sim <- prepare_SpreadFitFire_Raster(sim)
  } else {
    sim <- prepare_SpreadFitFire_Vector(sim)
  }
  invisible(sim)
}

#' Prepare the covariates and formula for fireSense_spreadFit
#'
#' Buffers each fire, joins the buffers to the fuel covariates of their data year and to annual
#' climate, and splits the result into annual and non-annual tables.
#'
#' @param sim a `simList`.
#' @return the `simList`, invisibly, with `fireSense_annualSpreadFitCovariates`,
#'   `fireSense_nonAnnualSpreadFitCovariates` `fireSense_spreadFormula`, `fireBufferedListDT`,
#'   `spreadFirePoints` and `spreadFirePolys`.
prepare_SpreadFit <- function(sim) {

  sim <- prepare_SpreadFitFires(sim)

  ## prep veg data ---------------------------------------------------------------------------------
  doAssertion <- getOption("fireSenseUtils.assertions", TRUE)
  fireSenseUtils::stopIfNonForestCannotBeYoung(P(sim)$nonForestCanBeYoungAge)

  ## sanity check the inputs
  lapply(sim$historicalClimateRasters, compareGeom, x = sim$rasterToMatch)

  ## when landcoverDT is included, as is the case here, non-forest pixels in cohortData are masked out
  ## this is necessary when LandR and fireSense have differing concepts of non-forest

  dig1 <- .robustDigest(list(sim$landcoverDTs, sim$flammableRTMs, sim$rstLCCs))
  dig1a <- .robustDigest(list(sim$cohortDatas, sim$pixelGroupMaps, sim$nonForest_timeSinceDisturbances))
  dig2 <- append(dig1, dig1a)

  fuelCovariates <- match.arg(P(sim)$fuelCovariates, c("domSecWetland", "species"))
  sim$fuelClassRoles <- list(domClass = NA_character_, secClass = NA_character_)
  if (identical(fuelCovariates, "domSecWetland")) {
    ## chosen once per ELF, on the vegetation of the fit's decision year (fitDecisionYear()), not
    ## independently for every data year -- a prediction must build the same dom_agb_*/sec_agb_*
    ## columns whichever year it is predicting
    dyEl <- fitDecisionYearName(sim)
    sim$fuelClassRoles <- Cache(fireSenseUtils::chooseDomSecFuelClasses,
                                cohortData = sim$cohortDatas[[dyEl]],
                                pixelGroupMap = sim$pixelGroupMaps[[dyEl]],
                                flammableRTM = sim$flammableRTMs[[dyEl]],
                                landcoverDT = sim$landcoverDTs[[dyEl]],
                                sppEquiv = sim$sppEquiv, fuelClassCol = P(sim)$fuelClassCol,
                                sppEquivCol = P(sim)$sppEquivCol, cutoffForYoungAge = P(sim)$cutoffForYoungAge,
                                .cacheExtra = dig2, omitArgs = c("cohortData", "pixelGroupMap", "flammableRTM", "landcoverDT"))
    message("fireSense_dataPrepFit: dominant fuel class = ", sim$fuelClassRoles$domClass,
            "; secondary = ", sim$fuelClassRoles$secClass)
  }

  ## treed wetland is a covariate only where there is enough of it to estimate (minCovariateProp), decided
  ## once per ELF for the fit's decision year (fitDecisionYear()) like the dom/sec classes; a prediction
  ## follows the fit's terms
  lccShare <- lccShareForYear(sim, fitDecisionYear(sim))
  treedWetlandLCC <- eval(formals(fireSenseUtils::fireSenseCovariatesCreate)$treedWetlandLCC)
  treedWetlandShare <- sum(lccShare[as.character(treedWetlandLCC)], na.rm = TRUE)
  useTreedWetland <- treedWetlandShare >= P(sim)$minCovariateProp
  message("fireSense_dataPrepFit: treed wetland is ", round(100 * treedWetlandShare, 1),
          "% of flammable pixels; ", if (useTreedWetland) "a" else "not a", " spread covariate")

  # fuels are not zeroed and there is no youngAge column: youngAge is added to each fire year's
  # annual table below
  vegData <- Map(f = fireSenseUtils::fireSenseCovariatesCreate,
                        cohortData = sim$cohortDatas,
                        pixelGroupMap = sim$pixelGroupMaps,
                        flammableRTM = sim$flammableRTMs,
                        landcoverDT = sim$landcoverDTs,
                        nonForest_timeSinceDisturbance = sim$nonForest_timeSinceDisturbances,
                        rstLCC = sim$rstLCCs,
                        MoreArgs = list(sppEquiv = sim$sppEquiv,
                                        sppEquivCol = P(sim)$sppEquivCol,
                                        fuelClassCol = P(sim)$fuelClassCol,
                                        cutoffForYoungAge = P(sim)$cutoffForYoungAge,
                                        missingLCCgroup = sim$missingLCCgroup,
                                        nonForestedLCCGroups = sim$nonForestedLCCGroups,
                                        fuelCovariates = fuelCovariates,
                                        domClass = sim$fuelClassRoles$domClass,
                                        secClass = sim$fuelClassRoles$secClass,
                                        treedWetland = useTreedWetland,
                                        nonForestCanBeYoungAge = P(sim)$nonForestCanBeYoungAge,
                                        studyAreaName = P(sim)$.studyAreaName,
                                        youngAge = FALSE
                        )
  ) |>
    Cache(.cacheExtra = dig2,
          omitArgs = c("landcoverDT", "flammableRTM", "cohortData", "pixelGroupMap", "nonForest_timeSinceDisturbance", "rstLCC"),
          .functionName = "spreadCovariatesCreate")
  # Add "year" column
  vegData <- Map(v = vegData, n = names(vegData), function(v, n) {
    v[, year := gsub("[[:alpha:]+]", "", n)]
    v
  })
  vegData <- rbindlist(vegData)
  
  ## the pixels of the ELF's core, where the spread fit scores area burned
  sim$fireSense_spreadFitCorePixels <- which(fireSenseUtils::inELFCore(seq_len(terra::ncell(sim$rasterToMatch)), sim$rasterToMatchLargeELF,
                                                                         grid = sim$rasterToMatch))

  ## each fire's target size is its burned area on the pixels the fit can burn, not its polygon area
  burnablePixels <- burnablePixelsByFireYear(sim$landcoverDTs, mod$allYears)
  burnableFires <- spreadFitBurnableFires(
    sim$fireBufferedListDT, sim$spreadFirePoints, burnablePixels,
    pixSizeHa = prod(res(sim$flammableRTMs[[1]])) / 1e4, minHa = minBurnableFireSizeHa(Par),
    idCol = fireIDColumn(sim$spreadFirePoints[[1]]))
  sim$fireBufferedListDT <- burnableFires$fireBufferedListDT
  sim$spreadFirePoints <- burnableFires$spreadFirePoints
  mod$allYears <- yearGroupsWithFire(mod$allYears, names(sim$fireBufferedListDT))

  ## join fire and veg data
  fireSenseVegData <- joinFireBuffersToVeg(sim$fireBufferedListDT, vegData, mod$allYears)

  ## with wholeLandscapeSpreadCovariates the non-annual tables below are made from vegData, so it is kept until then
  wholeSpreadCovariates <- isTRUE(P(sim)$wholeLandscapeSpreadCovariates)
  if (!wholeSpreadCovariates) {
    rm(vegData)
    gc()
  }

  ## TODO: lines from creation of vegData onwards should be reviewed. Seems redundant.
  ## TODO: should column ids be in vegData? currently pixels appear > 1 time, within a fire period
  #because they can be burned or unburned, or in >1 fire years that are < 10 years apart
  setnames(fireSenseVegData, "buffer", "burned")

  nonVegColnames <- c("pixelID", "burned", "ids", grep(fireSenseUtils::yearTxt, ignore.case = TRUE, colnames(fireSenseVegData), value = TRUE))
  vegCols <- setdiff(names(fireSenseVegData),
                     nonVegColnames)
  ## empty: all zero, or, for fuel (stored as log biomass), all on the logMinB floor
  dropCols <- fireSenseUtils::emptySpreadCovariates(fireSenseVegData, vegCols)

  ## spreadFit will fail if there are empty (all zero) columns
  if (length(dropCols) > 0) {
    message("Dropping column(s) from spreadFit covariate table: ",
            paste(dropCols, collapse = ", "))
    vegCols <- vegCols[!vegCols %in% dropCols]
    set(fireSenseVegData, NULL, dropCols, NULL)
  }

  if (isTRUE(doAssertion)) {
    ttt <- table(fireSenseVegData$burned)
    ratioZeroToOne <- ttt[1] / ttt[2]
    if (ratioZeroToOne < 5) {
      stop("The number of pixels in the fire buffers should be at least 5x the number of burned pixels\n",
           "Please create larger buffers around fires in fireBufferedListDT, e.g., via ",
           "fireSenseUtils::bufferToArea(..., areaMultiplier = multiplier)")
    }
  }

  ## This ELF's spread climate variable(s), set by Init() when there is a ledger
  spreadVars <- mod$spreadFormulaClimate %||% sim$climateVariablesForFire$spread
  ## spread = "auto": the climate variable that best separates this study area's bad fire years
  ## (R/fireClimateVariables.R)
  if (identical(spreadVars, "auto")) {
    sim$spreadClimateSelection <- autoSpreadClimate(sim$historicalClimateRasters, sim$fireBufferedListDT,
                                                    fireYears = P(sim)$fireYears,
                                                    candidates = P(sim)$spreadClimateCandidates)
    spreadVars <- sim$spreadClimateSelection[chosen == TRUE, var]
    message("Spread climate variable (auto): ", spreadVars,
            "; bad-fire-year AUC: ", paste0(sim$spreadClimateSelection$var, " ",
                                            round(sim$spreadClimateSelection$auc, 2), collapse = ", "))
  }
  ## prediction takes every ELF's variables (Init()'s union) and this one's
  sim$climateVariablesForFire$spread <- union(setdiff(sim$climateVariablesForFire$spread, "auto"), spreadVars)

  ## vegCols has no "youngAge" (it is in the annual tables) but, in principle, it could hold the
  ## spread climate variable name; both are added explicitly below, so they must be excluded here or
  ## the formula lists them twice and terms() silently drops the duplicate, leaving one fewer term
  ## than parameters.
  vegColsForRHS <- setdiff(vegCols, c(youngAgeTxt, spreadVars))
  ## a reused fit's split (mod$spreadClimateSplit) can differ from the parameter
  checkSpreadInteractions(Par$spreadInteractions, Par$spreadCovariates)
  RHS <- spreadRHS(Par$spreadCovariates, spreadVars, vegColsForRHS, Par$spreadInteractions, useClimateSplit(mod, Par),
                   climateCurve = useClimateCurve(mod, Par))

  ## this is a funny way to get years but avoids years with 0 fires
  allYears <- unname(unlist(mod$allYears))
  yearsWithFire <- allYears[allYears %in% names(sim$fireBufferedListDT)]

  #### prep climate data ####

  spreadClimate <- sim$historicalClimateRasters[spreadVars]
  #don't need climate data for years outside fire years
  spreadClimate <- lapply(spreadClimate, FUN = function(x){
    x <- terra::subset(x, subset = names(x) %in% paste0(fireSenseUtils::yearTxt, P(sim)$fireYears))
  })

  colsToExtract <- c("pixelID", vegCols)
  firePixels <- allFirePixelsByYear(sim)

  ## the pixels of each fire year the tables are made for: the fire buffers, or with
  ## wholeLandscapeSpreadCovariates every burnable pixel of the ELF (the fires stay those of fireBufferedListDT)
  pixelsByYear <- if (wholeSpreadCovariates) {
    lapply(burnablePixels[unlist(mod$allYears)], function(p) data.table(pixelID = p))
  } else {
    sim$fireBufferedListDT
  }

  ## group the annual covariates by data year
  annualCovariates <- annualSpreadCovariates(
    pixelsByYear, spreadClimate, mod$allYears, burnablePixels,
    tsds = sim$nonForest_timeSinceDisturbances, firePixelsByYear = firePixels,
    cutoffForYoungAge = P(sim)$cutoffForYoungAge, climateSplit = useClimateSplit(mod, Par),
    climateCurve = if (useClimateCurve(mod, Par)) mod$climateCurvePars %||% TRUE else FALSE)
  sim$climateCurvePars <- attr(annualCovariates, fireSenseUtils::spreadFitClimateCurveParsTxt)

  # Confirm that YoungAge is the right amount. If there are "normal" amount of fires,
  #  then it should be < 0.2
  propYoungAge <- unlist(unlist(unname(
    lapply(annualCovariates, function(ac)
      lapply(ac, function(x) if (NROW(x)) mean(x$youngAge)))), recursive = FALSE))
  lotsOfYA <- propYoungAge > 0.2
  if (any(lotsOfYA, na.rm = TRUE))
    warning("There are individual years with >20% of the pixels in YoungAge; confirm this is ",
            "expected... ", paste(names(propYoungAge)[lotsOfYA %in% TRUE], collapse = ", ")
            )

  sim$fireSense_annualSpreadFitCovariates <- do.call(c, unname(annualCovariates))

  # nonAnnuals are the fuels (per data year) and fire occurrence; youngAge and climate are in the annual tables
  nonAnnuals <- Map(yrsChar = mod$allYears, yrGroup = names(mod$allYears), function(yrsChar, yrGroup) {
    yrsNum <- gsub("[^0-9]", "", yrsChar) |> as.integer()
    veg <- if (wholeSpreadCovariates) {
      vegData[year == as.integer(yrGroup)]
    } else {
      fireSenseVegData[year < max(yrsNum) & year >= as.integer(yrGroup)]
    }
    nonAnnualSpreadCovariates(veg, colsToExtract)
  })
  sim$fireSense_nonAnnualSpreadFitCovariates <- nonAnnuals
  if (wholeSpreadCovariates) {
    rm(vegData)
    gc()
  }

  if (is.null(sim$fireSense_spreadFormula)) {
    sim$fireSense_spreadFormula <- spreadFormula(RHS, Par$spreadIntercept)
  }

  return(invisible(sim))
}

#' Is the spread climate split into a between-year and a within-year term?
#'
#' A fit reused from the ledger (`mod$spreadClimateSplit`, set by `Init()` from the row's coefficient names) keeps
#' its own split; otherwise the `spreadClimateSplit` parameter decides.
#'
#' @param mod,Par the module's `mod` and `Par`.
#' @return logical(1).
useClimateSplit <- function(mod, Par) isTRUE(mod$spreadClimateSplit %||% Par$spreadClimateSplit)

#' Does the spread climate have a curve term?
#'
#' A fit reused from the ledger (`mod$spreadClimateCurve`, set by `Init()` from the row's coefficient names) keeps
#' its own curve terms; otherwise the `spreadClimateCurve` parameter decides.
#'
#' @param mod,Par the module's `mod` and `Par`.
#' @return logical(1).
useClimateCurve <- function(mod, Par) isTRUE(mod$spreadClimateCurve %||% Par$spreadClimateCurve)

#' The annual spread covariates of the given pixels
#'
#' Climate of each fire year's pixels, then `youngAge`, grouped by data year. `prepare_SpreadFit()` calls it
#' with the fire-buffer pixels for the fit and, if `wholeLandscapeSpreadCovariates`, with every burnable
#' pixel, so both have the same names and columns.
#'
#' @param pixelsByYear list named `year<year>` of data.tables with `pixelID`, the pixels wanted in each fire year.
#' @param spreadClimate list of climate `SpatRaster`s, named by variable, with a layer per fire year.
#' @param allYears list named by data year of the `year<year>` fire years that use it, as `mod$allYears`.
#' @param burnablePixels from [burnablePixelsByFireYear()]: only these pixels are kept.
#' @param tsds,firePixelsByYear,cutoffForYoungAge see [addAnnualYoungAge()].
#' @param climateSplit logical; `TRUE` replaces each climate variable `C` by `C_yr`, the year's median of `C` over
#'   the burnable pixels, and `C_dev`, `C` minus it ([fireSenseUtils::splitSpreadClimate()]).
#' @param climateCurve `FALSE` (none); `TRUE`, which adds `C_curve = softplus(C - k, s)` for each climate variable `C`, with `k` and `s`
#'   the median and sd of `C` over the burnable pixels of all the years ([fireSenseUtils::climateCurvePars()]); or the
#'   `c(k = , s = )` of each variable (a named list) of a reused fit, used as they are ([fireSenseUtils::addClimateCurve()]). `C` stays.
#' @return list named by data year of lists named `year<year>` (every year of `allYears`, empty if no pixels)
#'   of data.tables of `pixelID`, the climate variables (or their terms) and `youngAge`. With `climateCurve` its attribute
#'   `fireSenseUtils::spreadFitClimateCurveParsTxt` is `k` and `s` of each variable.
annualSpreadCovariates <- function(pixelsByYear, spreadClimate, allYears, burnablePixels, tsds,
                                   firePixelsByYear, cutoffForYoungAge, climateSplit = FALSE, climateCurve = FALSE) {
  ## only these pixels of each year are read from the rasters; the join below keeps no others
  climateAt <- function(Index)
    climateRasterToDataTable(historicalClimateRasters = spreadClimate, Index = Index) |>
      Cache(userTags = c("climateRasterToDataTable", names(spreadClimate)))
  climateDT <- climateAt(pixelsByYear)

  fbl <- rbindlist(pixelsByYear, idcol = fireSenseUtils::yearTxt)
  rmCols <- setdiff(colnames(fbl), c("pixelID", fireSenseUtils::yearTxt))
  set(fbl, NULL, rmCols, NULL)
  fbl <- climateDT[fbl, on = c(fireSenseUtils::yearTxt, "pixelID"), nomatch = NULL]
  useCurve <- !isFALSE(climateCurve)
  if (isTRUE(climateSplit) || isTRUE(climateCurve)) {
    ## the median is over each year's burnable pixels of the ELF (what a prediction has), not over the fitted pixels
    burnableIndex <- lapply(burnablePixels[names(pixelsByYear)], function(p) data.table(pixelID = fireSenseUtils::climateSplitRefPixels(p)))
    burnableClimate <- climateAt(burnableIndex)
  }
  ## the curve is of the pixel's own value, so it is made before the split removes the variable
  pars <- if (useCurve) {
    if (isTRUE(climateCurve)) fireSenseUtils::climateCurvePars(burnableClimate, names(spreadClimate)) else climateCurve
  }
  if (useCurve) fireSenseUtils::addClimateCurve(fbl, pars)
  if (isTRUE(climateSplit))
    fireSenseUtils::splitSpreadClimate(fbl, names(spreadClimate), burnableClimate, by = fireSenseUtils::yearTxt)

  annuals <- split(fbl, by = fireSenseUtils::yearTxt, keep.by = FALSE)

  # keep an (empty) annual table for years that have no pixels, so the colnames stay
  missingYears <- setdiff(unlist(allYears), names(annuals))
  for (my in missingYears) # keep the colnames even though NROW is 0
    annuals[[my]] <-  annuals[[1]][0]
  annuals <- annuals[order(names(annuals))]

  annualCovariates <- Map(yrsChar = allYears, function(yrsChar) annuals[yrsChar])

  ## get rid of nonflammable pixels (their time since disturbance is NA, which is never young)
  annualCovariates <- lapply(annualCovariates, function(ac) {
    Map(x = ac, fy = names(ac), function(x, fy) x[pixelID %in% burnablePixels[[fy]], ])
  })

  ## youngAge of each fire year's pixels: the data year's time since disturbance aged to that year,
  ## reset by every fire since (all fires, not only those fitted). spreadFit clears fuel, non-forest
  ## land cover and treed wetland where it is 1, after joining these annual tables to the fuels.
  annualCovariates <- addAnnualYoungAge(annualCovariates, tsds = tsds, firePixelsByYear = firePixelsByYear,
                                        cutoffForYoungAge = cutoffForYoungAge)
  if (useCurve) attr(annualCovariates, fireSenseUtils::spreadFitClimateCurveParsTxt) <- pars
  annualCovariates
}

#' The non-annual (fuel) spread covariates of one data year
#'
#' @param veg data.table with `pixelID` and the covariates, the rows of one data year (a fire-buffer join,
#'   or the whole landscape's covariates).
#' @param colsToExtract character, `pixelID` and the covariate columns to keep.
#' @return data.table of `colsToExtract`, without `NA` rows, one row per pixel.
nonAnnualSpreadCovariates <- function(veg, colsToExtract) {
  veg[, .SD, .SDcols = colsToExtract] %>%
    na.omit(.) %>%
    as.data.table(.) %>%
    .[!duplicated(pixelID), ]
}

#' Land-cover shares of flammable pixels, for one year
#'
#' The land cover is the data year `year`'s vegetation comes from: the latest data year strictly before
#' `year` ([vegetationDataYear()], the rule [yearGroups()] assigns a vegetation year to each fire year with). Read from the per-year lists `sim$rstLCCs` and `sim$flammableRTMs` (named `year<dataYear>`),
#' never from `sim$rstLCC_RTM` and `sim$flammableRTM`: `fireSense_dataPrepPredict` overwrites those two
#' with the year it predicts (a hindcast of 1985 sets 1985), and what is a spread covariate of a fit
#' must not change with the year predicted.
#'
#' @param sim a `simList` with `rstLCCs` and `flammableRTMs`.
#' @param year integer, the fire year the shares are for (see [fitDecisionYear()] for a fit).
#' @return as `fireSenseUtils::lccFlammableShare()`.
lccShareForYear <- function(sim, year) {
  el <- fireSenseUtils::dataYearElement(sim$rstLCCs, year, before = TRUE)
  fireSenseUtils::lccFlammableShare(sim$rstLCCs[[el]], sim$flammableRTMs[[el]])
}

#' The data year of the simulation's starting vegetation
#'
#' Biomass_borealDataPrep builds the simulation's starting vegetation for its own `dataYear`, from the
#' `rstLCC` and `standAgeMap` this module hands it, so those must be that year's elements of `rstLCCs` and
#' `standAgeMaps`. Handing it the last of `dataYears` gave a hindcast that starts from SCANFI 1985 the
#' 2020 stand ages on 1985 biomass and species.
#'
#' @param rstLCCs the per-year list (named `year<dataYear>`).
#' @param dataYear Biomass_borealDataPrep's `dataYear`; `NULL` or `NA` (module not in the simulation)
#'   gives the last element.
#' @return the element name: that of the latest data year at or before `dataYear`
#'   (`fireSenseUtils::dataYearElement()`).
vegStartYearName <- function(rstLCCs, dataYear) {
  if (!length(dataYear) || is.na(dataYear)) return(tail(names(rstLCCs), 1))
  fireSenseUtils::dataYearElement(rstLCCs, dataYear)
}

#' The year a fit's structure decisions are for
#'
#' The structure of the spread model -- whether treed wetland is a term (`minCovariateProp`), how the
#' non-forest classes are grouped (`assessFuelClasses()`), the dominant and secondary fuel classes
#' (`chooseDomSecFuelClasses()`) -- is decided once per ELF, at fit time, for all of `fireYears`, and a
#' prediction takes it from the fit's ledger row. It is decided for the last fire year,
#' `max(P(sim)$fireYears)`, whose vegetation data year ([vegetationDataYear()]) is the latest the fit uses and
#' the one a prediction starts from. A hindcast's `fireSense_dataPrepFit` run (same `fireYears`, the
#' ledger row already there) makes the same decision, whatever its `dataYears` or the year it predicts.
#'
#' @param sim a `simList`.
#' @return integer year.
#' @rdname fitDecisionYear
fitDecisionYear <- function(sim) {
  max(P(sim)$fireYears)
}

#' @return `fitDecisionYearName()`: the name (`year<dataYear>`) of that year's element of the per-year
#'   lists (`cohortDatas`, `rstLCCs`, ...; they share `rstLCCs`' names), `fireSenseUtils::dataYearElement()`.
#' @rdname fitDecisionYear
fitDecisionYearName <- function(sim) {
  fireSenseUtils::dataYearElement(sim$rstLCCs, fitDecisionYear(sim), before = TRUE)
}

#' Fire buffers and ignition points from `historicalFireRaster`
#'
#' Not currently supported: stops with an error. The code after the `stop()` predates the
#' per-data-year `flammableRTMs` and `landcoverDTs` and must be revised before use.
#'
#' @param sim a `simList`.
#' @return the `simList`, invisibly, with `fireBufferedListDT` and `spreadFirePoints`.
prepare_SpreadFitFire_Raster <- function(sim) {
  stop("these methods need to be revised for the two flammable RTMs, two landcoverDTs")
  historicalFireRaster <- sim$historicalFireRaster

  ## build initial burn IDs by buffering  - then using clump(raster) or patches(terra)
  ## historical fire Raster is currently not in outputs - if assigned to sim here, it should be added
  ## as we modify it by removing non-flammable fires.

  historicalFireRaster <- mask(historicalFireRaster, sim$flammableRTM,
                               maskvalues = 0, updatevalue = NA)

  nCores <- ifelse(grepl("Windows", Sys.info()[["sysname"]]), 1L, length(Par$fireYears))

  ## this is analogous to buffer to area but for raster datasets as opposed to polygon
  ## the inner looping function is very similar - one difference is that non-flammable
  ## pixels do not count toward the buffer size, unlike the polygonal version.
  sim$fireBufferedListDT <- rasterFireBufferDT(years =  P(sim)$fireYears,
                                               fireRaster = historicalFireRaster,
                                               flammableRTM = sim$flammableRTM,
                                               bufferForFireRaster = P(sim)$bufferForFireRaster, verb = 1,
                                               areaMultiplier = eval(P(sim)$areaMultiplier),
                                               minSize = P(sim)$minBufferSize,
                                               cores = nCores) |>
    Cache(userTags = c(currentModule(sim), "rasterFireBufferDT"))
  ## TODO: test that this is the correct method for missing years
  missingYears <- unlist(lapply(sim$fireBufferedListDT, is.null))

  if (any(missingYears)) {
    actualFireYears <- P(sim)$fireYears[!missingYears]
    sim$fireBufferedListDT <- sim$fireBufferedListDT[!missingYears]
  }

  ## next up: generate spread fire points. no harmonization is needed with this approach :)
  sim$spreadFirePoints <- lapply(sim$fireBufferedListDT,
                                 rasterFireSpreadPoints,
                                 flammableRTM = sim$flammableRTM)

  ## TODO: this is temporary while we migrate out of spatial/raster constructs
  ## the fireSenseUtils::yearTxt prefix is added by fireSenseUtils::makeLociList - discuss what to do
  tempFun <- function(pts, year){
    pts$YEAR <- year
    return(pts)
  }

  sim$spreadFirePoints <- Map(pts = sim$spreadFirePoints,
                              year = P(sim)$fireYears[!missingYears], f = tempFun)
  names(sim$spreadFirePoints) <- names(sim$fireBufferedListDT)

  return(invisible(sim))
}

#' Fire buffers and ignition points from fire polygons
#'
#' Drops fires that are not escapes (`escapeSizeHa`, `fireCauses`), then, per data year, buffers the fires and
#' harmonizes polygons and points with `fireSenseUtils::harmonizeFireData`. Data years with no fires are dropped
#' from `mod$allYears`. Then `fireSenseUtils::escapeFireSet()` gives each escape its start (the harmonized point)
#' and whether it is in the core (`rasterToMatchLargeELF`); only core-start fires stay in `spreadFirePoints` and
#' `fireBufferedListDT`, so the buffer-start fires are not fitted.
#'
#' @param sim a `simList`.
#' @return the `simList`, invisibly, with `fireBufferedListDT`, `spreadFirePoints`, `spreadFirePolys` and
#'   `escapeFireSet`.
prepare_SpreadFitFire_Vector <- function(sim) {

  # prep fire data -----------------------------------------------------------------
  IDvar <- fireIDColumn(sim$spreadFirePolys[[1]])
  if (is.null(sim$spreadFirePolys[[1]][[IDvar]])) {
    stop("firePolys needs a numeric an ID column, such as FIRE_ID, NFIREID")
  }

  if (!is.numeric(sim$spreadFirePolys[[1]][[IDvar]]) | !is.numeric(sim$spreadFirePoints[[1]][[IDvar]])) {

    message("need numeric FIRE_ID column in fire polygons and points. Coercing to numeric...")
    #this is true of the current NFBB
    origNames <- names(sim$spreadFirePolys)
    PointsAndPolys <- Map(year = names(sim$spreadFirePolys),
                          function(year, polys = sim$spreadFirePolys, points = sim$spreadFirePoints) {
                            polys <- polys[[year]]
                            points <- points[[year]]
                            ## ensure matching IDs
                            points <- withIDsIn(points, polys, IDvar)
                            polys <- withIDsIn(polys, points, IDvar)
                            points[[IDvar]] <- as.numeric(as.factor(points[[IDvar]][[IDvar]]))
                            polys[[IDvar]] <- as.numeric(as.factor(polys[[IDvar]][[IDvar]]))
                            return(list(polys = polys, points = points))
                          })
    sim$spreadFirePoints <- Map(x = PointsAndPolys, function(x) x[["points"]])
    sim$spreadFirePolys <- Map(x = PointsAndPolys, function(x) x[["polys"]])
    rm(PointsAndPolys)
  }

  ## fires of the requested causes only, and no prescribed burn
  ofCauses <- lapply(sim$spreadFirePolys, function(p) {
    p <- fireSenseUtils::modelledFires(p, Par$fireCauses, "nbac")
    if (NROW(p)) p
  })
  sim$spreadFirePolys <- ofCauses[!sapply(ofCauses, is.null)]
  if (length(sim$spreadFirePolys) == 0) {
    stop("no fire polygons of cause ", paste(Par$fireCauses, collapse = ", "), " (fireCauses)")
  }

  ## the spread model is fitted to escaped fires only: at least escapeSizeHa, and more than one pixel.
  ## harmonizeFireData() builds a buffer for every polygon it is given, so they are filtered here; the start points
  ## follow their polygons, and escapeFireSet() below finds nothing left to filter.
  definition <- fireSenseUtils::escapeDefinitionOf(sim)
  pixSizeHa <- prod(res(sim$flammableRTMs[[1]])) / 1e4
  sim$spreadFirePolys <- lapply(sim$spreadFirePolys, function(x) {
    x <- fireSenseUtils::escapedFires(x, definition$escapeSizeHa, pixSizeHa, sizeCol = fireSenseUtils::polySizeColTxt)
    if (nrow(x) > 0) x else NULL
  })
  sim$spreadFirePolys[sapply(sim$spreadFirePolys, is.null)] <- NULL
  sim$spreadFirePoints <- Map(pts = sim$spreadFirePoints[names(sim$spreadFirePolys)], polys = sim$spreadFirePolys,
                              function(pts, polys) withIDsIn(pts, polys, IDvar))
  ## this covers when years are NA, which are caused by fire years with no available data

  ## years run separately because flammableRTM is different
  allYearsVect <- unlist(mod$allYears)
  nCores <- ifelse(grepl("Windows", Sys.info()[["sysname"]]), 1L,
                   sum(names(sim$spreadFirePolys) %in% allYearsVect))
  pointsIDcolumn <- grep("ID$", names(sim$spreadFirePolys[[1]]), value = TRUE)[1]

  # There may be entire decades with no fires
  mod$allYears <- yearGroupsWithFire(mod$allYears, names(sim$spreadFirePolys))
  
  harmonizeds <- Map(yr = mod$allYears, nam = names(mod$allYears),
                     function(yr, nam) {
    yrNam <- fireSenseUtils::dataYearElement(sim$flammableRTMs, as.integer(nam))
    harmonizeFireData(
      firePolys = sim$spreadFirePolys[names(sim$spreadFirePolys) %in% yr], ## protects from missing years
      flammableRTM = sim$flammableRTMs[[yrNam]],
      spreadFirePoints = sim$spreadFirePoints[names(sim$spreadFirePoints) %in% yr], ## protects from missing years
      areaMultiplier = eval(P(sim)$areaMultiplier),
      minSize = P(sim)$minBufferSize,
      pointsIDcolumn = pointsIDcolumn,
      cores = nCores
    ) |>
      Cache(.functionName = paste0("harmonizedFireData_", yrNam),
      ## the key covers harmonizeFireData's own code, not the functions it calls
      .cacheExtra = fireSenseUtils::harmonizeFireDataDeps(),
      userTags = c("harmonizeFireData", P(sim)$.studyAreaName))
  }
  )

  sim$fireBufferedListDT <- Map(pp = harmonizeds, function(pp) pp[["fireBufferedListDT"]]) |>
    unname() |> unlist(recursive = FALSE)
  sim$spreadFirePoints <- Map(pp = harmonizeds, function(pp) pp[["spreadFirePoints"]]) |>
    unname() |> unlist(recursive = FALSE)
  sim$spreadFirePolys <- Map(pp = harmonizeds, function(pp) pp[["firePolys"]]) |>
    unname() |> unlist(recursive = FALSE)

  omitYears <- sapply(sim$spreadFirePoints, is.null)
  if (any(omitYears)) {
    sim$fireBufferedListDT[omitYears] <- NULL
    sim$spreadFirePolys[omitYears] <- NULL
    sim$spreadFirePoints[omitYears] <- NULL
  }

  ## drop fire years from these lists that don't have any buffer points post-harmonization
  sim$spreadFirePolys <- Map(year = names(sim$spreadFirePolys), function(year) {
    poly <- sim$spreadFirePolys[[year]]
    point <- sim$spreadFirePoints[[year]]
    poly <- withIDsIn(poly, point, IDvar)
    return(poly)
  })

  ## A fire belongs to this ELF if its start (the harmonized point) is in the core, rasterToMatchLargeELF == 2;
  ## the buffer only removes edge effects. Fires that start in the buffer are not fitted at all. They stay in
  ## `escapeFireSet` and `spreadFirePolys`, so the ignition and escape data can leave their NFDB points out too.
  sim$escapeFireSet <- escapeStartsByDataYear(sim$spreadFirePolys, sim$spreadFirePoints, sim$flammableRTMs,
                                              mod$allYears, sim$rasterToMatchLargeELF, definition, IDvar)
  coreIDs <- coreFireIDs(sim$escapeFireSet, IDvar)
  sim$spreadFirePoints <- Map(pts = sim$spreadFirePoints, keep = coreIDs[names(sim$spreadFirePoints)],
                              function(pts, keep) withIDsIn(pts, keep, IDvar))
  sim$fireBufferedListDT <- Map(fb = sim$fireBufferedListDT, keep = coreIDs[names(sim$fireBufferedListDT)],
                                function(fb, keep) fb[fb$ids %in% keep, ])
  noCore <- vapply(sim$spreadFirePoints, function(p) NROW(p) == 0L, logical(1))
  sim$spreadFirePoints <- sim$spreadFirePoints[!noCore]
  sim$fireBufferedListDT <- sim$fireBufferedListDT[names(sim$spreadFirePoints)]
  if (!length(sim$spreadFirePoints))
    stop("no fire starts in the core (rasterToMatchLargeELF == ", fireSenseUtils::fireSenseELFCoreValue, ")")
  return(invisible(sim))

}

#' Prepare the covariates for fireSense_ignitionFit
#'
#' Aggregates fuel, climate and lightning covariates by `igAggFactor` and counts the ignitions in
#' each coarse pixel and year. The ignitions are the NFDB points that start in the core (`rasterToMatchLargeELF`),
#' made by `fireSenseUtils::escapeIgnitionPoints()` from `ignitionFirePoints` and `escapeFireSet`, so it runs
#' after `prepare_SpreadFit()`: the points of fires that start in the buffer are left out, and a core-start escape
#' that no point matches adds one at its start. Sets `mod$allYears`. No formula is built: fireSense_ignitionFit
#' fits with xgboost, which does not use one.
#'
#' @param sim a `simList`.
#' @return the `simList`, invisibly, with `fireSense_ignitionCovariates`, `ignitionFitRTM` and
#'   `lightningMaps`; `ignitionFirePoints` is now the core points, with column `escaped`.
prepare_IgnitionFit <- function(sim) {

  ## The ignition and escape models are trained on the NFDB points that start in the core, with the points of
  ## escape polygons that start in the buffer left out, and an ignition (and an escape) at the start of each
  ## core-start escape polygon that no point matches (Eliot, 2026-11-10).
  if (!is.null(sim$spreadFirePolys)) {
    definition <- fireSenseUtils::escapeDefinitionOf(sim)
    ## without prepSpreadFitData (ignition only) the starts are the polygons' snapped centroids, as it makes them
    fireSet <- sim$escapeFireSet %||%
      escapeStartsByDataYear(sim$spreadFirePolys, NULL, sim$flammableRTMs, fitYearNames(Par),
                             sim$rasterToMatchLargeELF, definition, NULL)
    points <- fireSenseUtils::escapeIgnitionPoints(
      sim$ignitionFirePoints, sim$spreadFirePolys, fireSet, sim$rasterToMatchLargeELF, definition = definition,
      pixSizeHa = prod(res(sim$flammableRTMs[[1]])) / 10000)
    sim$ignitionFirePoints <- clipPointsToStudyArea(points, mod$studyAreaUnion)
  }

  stopifnot(
    "all ignitionFirePoints are not within studyArea" = identical(
      nrow(st_as_sf(sim$ignitionFirePoints)),
      nrow(st_intersection(st_as_sf(sim$ignitionFirePoints), st_as_sf(mod$studyAreaUnion)))
    )
  )

  fireSenseUtils::stopIfNonForestCannotBeYoung(P(sim)$nonForestCanBeYoungAge)

  dig1 <- .robustDigest(list(sim$landcoverDTs, sim$flammableRTMs))
  dig1a <- .robustDigest(list(sim$cohortDatas, sim$pixelGroupMaps, sim$nonForest_timeSinceDisturbances))
  dig2 <- append(dig1, dig1a)

  ## ignition won't have same years as spread so we do not use names of init objects
  ## The reason is some years may have ignitions but no fires, e.g. 2010 in RIA
  years <- fitYearNames(Par)
  mod$allYears <- years
  allYearsVect <- unlist(mod$allYears)

  ## youngAge is resolved for every fire year (fireSenseUtils::youngAgeAtYear()), over all pixels and
  ## all fires, then aggregated with the fuels: one coarse raster stack per fire year, not per data year
  firePixels <- allFirePixelsByYear(sim)
  fuelCovsCoarse <- Map(
    f = function(..., fact = P(sim)$igAggFactor, rasTemplate = sim$flammableRTM) {
      fireSenseUtils::prepare_FuelCovsCoarseByYear(..., rasTemplate = rasTemplate, fact = fact,
                                                   firePixelsByYear = firePixels)
    },
    cohortData = sim$cohortDatas,
    pixelGroupMap = sim$pixelGroupMaps,
    flammableRTM = sim$flammableRTMs,
    landcoverDT = sim$landcoverDTs,
    nonForest_timeSinceDisturbance = sim$nonForest_timeSinceDisturbances,
    years = years,
    dataYear = as.integer(names(years)),
    MoreArgs = list(sppEquiv = sim$sppEquiv,
                    sppEquivCol = P(sim)$sppEquivCol,
                    fuelClassCol = P(sim)$fuelClassCol,
                    cutoffForYoungAge = P(sim)$cutoffForYoungAge,
                    missingLCCgroup = sim$missingLCCgroup,
                    nonForestedLCCGroups = sim$nonForestedLCCGroups,
                    nonForestCanBeYoungAge = P(sim)$nonForestCanBeYoungAge,
                    studyAreaName = P(sim)$.studyAreaName
    ))  |>
    Cache(.cacheExtra = list(prepare_FuelCovsCoarseByYear = fireSenseUtils::prepare_FuelCovsCoarseByYear,
                             fuelCovsToCoarse = fireSenseUtils::fuelCovsToCoarse,
                             fireSenseCovariatesCreate = fireSenseUtils::fireSenseCovariatesCreate,
                             youngAgeAtYear = fireSenseUtils::youngAgeAtYear, dig2,
                             firePixels = .robustDigest(firePixels)),
          omitArgs = c("landcoverDT", "flammableRTM", "cohortData", "pixelGroupMap",
                       "nonForest_timeSinceDisturbance"),
          .functionName = "ignitionCovariatesCreate")


  # Climate data
  ignitionClimateCoarse <- prepare_ignitionClimate(
    ignitionClimateList = sim$historicalClimateRasters[sim$climateVariablesForFire$ignition],
    fact = P(sim)$igAggFactor,
    digest = dig2)

  sim$lightningMaps <- prepare_LightningData(sim$rasterToMatch, P(sim)$igAggFactor,
                                             dPath = inputPath(sim))

  do.call(compareGeom, unname(Reduce(append, list(sim$lightningMaps, ignitionClimateCoarse,
                                                             unlist(fuelCovsCoarse, recursive = FALSE)))))

  #assume that if multiple climate variables are present, they are of equal length
  #else bigger problems exist
  whAvailable <- allYearsVect %in% names(ignitionClimateCoarse[[1]])
  yearsNotAvailable <- allYearsVect[!whAvailable]

  ## Explicitly requested fire years must never be dropped quietly
  checkClimateYears(allYearsVect, whAvailable)

  ## join fuel class, LCC, and climate, subsetting to flamIndex, calculating n of ignitions

  sim$fireSense_ignitionCovariates <-
    mergePreparedCovs(years, fuelCovsCoarse, sim$ignitionFirePoints, sim$nonForestedLCCGroups,
                      ignitionClimateCoarse, sim$lightningMaps["lightningDays"], 
                      digest = append(dig2, list(P(sim)$igAggFactor))) |>
    fireSenseUtils::addCoreFraction(years, sim$flammableRTMs, sim$rasterToMatchLargeELF, P(sim)$igAggFactor)

  ## make new ignition object, ignitionFitRTM
  sim$ignitionFitRTM <- rast(fuelCovsCoarse[[1]][[1]][[1]])
  sim$ignitionFitRTM <- setValues(sim$ignitionFitRTM, 1) ## avoids a warning
  attributes(sim$ignitionFitRTM)$nonNAs <- nrow(sim$fireSense_ignitionCovariates)

  ## assign mean forest biomass- for use in plotting in ignitionFit
  tempCD <- LandR::addPixels2CohortData(tail(sim$cohortDatas, 1)[[1]], tail(sim$pixelGroupMaps, 1)[[1]])
  bPerPixel <- tempCD[age > 0, .(bPerPixel = sum(B)), .(pixelIndex)]
  meanForestB <- mean(bPerPixel$bPerPixel)
  attr(sim$ignitionFitRTM, "meanForestB") <- meanForestB
  rm(tempCD, bPerPixel)

  return(invisible(sim))
}

#' The fire years, by data year, as `year<year>` names
#'
#' @param Par the module's parameters.
#' @return named list of character vectors, one per group of `yearGroups()`.
fitYearNames <- function(Par) {
  years <- yearGroups(Par$dataYears, Par$fireYears, FALSE)
  Map(y = years, function(y) paste0(fireSenseUtils::yearTxt, y))
}

#' The prep events to schedule for `whichModulesToPrepare`
#'
#' Preparing `fireSense_ignitionFit` schedules `prepIgnitionFitData` and `prepEscapeFitData`: that module
#' fits ignition and escape, and the escape data need the ignition prep. `fireSense_EscapeFit` no longer
#' exists, so a project still naming it stops. With `ignitionPrep = FALSE` (`fitPrepNeeded(sim, "fireSense_ignitionFit")`) neither is
#' scheduled, and nor is `prepSpreadFitFireData`, which only they need when the spread covariates are skipped.
#'
#' @param which character, `P(sim)$whichModulesToPrepare`.
#' @param fitPrep logical; `FALSE` makes no spread covariates (`fitPrepNeeded()`); with `ignitionPrep` it makes the
#'   spread fire data (`prepSpreadFitFireData`), which the ignition and escape data need.
#' @param ignitionPrep logical; `FALSE` leaves out the ignition and escape prep (`fitPrepNeeded(sim, "fireSense_ignitionFit")`).
#' @return character, event names in the order to schedule them.
prepEventsToSchedule <- function(which, fitPrep = TRUE, ignitionPrep = TRUE) {
  if ("fireSense_EscapeFit" %in% which)
    stop("fireSense_EscapeFit no longer exists as a module; escape data are prepared with ",
         "fireSense_ignitionFit. Remove it from parameter whichModulesToPrepare.")
  if (!all(which %in% c("fireSense_spreadFit", "fireSense_ignitionFit")))
    stop("unrecognized module to prepare - review parameter whichModulesToPrepare")
  ## spread first: its fire start points place the ignitions of fire polygons without an ignition point
  c(if ("fireSense_spreadFit" %in% which && fitPrep) "prepSpreadFitData",
    if ("fireSense_spreadFit" %in% which && !fitPrep && "fireSense_ignitionFit" %in% which &&
        ignitionPrep) "prepSpreadFitFireData",
    if ("fireSense_ignitionFit" %in% which && ignitionPrep) c("prepIgnitionFitData", "prepEscapeFitData"))
}

#' Will a fit, profile or validation read this module's prep?
#'
#' Always, unless `skipUnusedFitPrep` and `fireSenseUtils::fitDataNeeded()` is `FALSE`. For `fireSense_spreadFit`
#' (the spread covariates) it takes this job's `doFit`, `heldOutFold` and that module's `mode`. For
#' `fireSense_ignitionFit` (the ignition and escape data) it takes that module's own `doFit`, resolved as it does
#' (`fireSenseUtils::moduleDoFit()`; NA if the simList has no `fireSense_ignitionFit` parameters); `heldOutFold` and `mode` are the spread fit's and do not apply.
#' The ledger is not known here (`Init()` reads it after the events are scheduled), so `doFit` NA counts as a
#' job that may fit.
#'
#' @param sim a `simList`.
#' @param module `"fireSense_spreadFit"` or `"fireSense_ignitionFit"`.
#' @return logical, length one.
fitPrepNeeded <- function(sim, module = "fireSense_spreadFit") {
  if (!isTRUE(P(sim)$skipUnusedFitPrep)) return(TRUE)
  SpaDES.core::paramCheckOtherMods(sim, "skipUnusedFitPrep", ifSetButDifferent = "error")
  ## doFit is the spread fit's (this module and fireSense_spreadFit); fireSense_ignitionFit's may differ
  SpaDES.core::paramCheckOtherMods(sim, "doFit", moduleToUse = "fireSense_spreadFit", ifSetButDifferent = "error")
  if (module == "fireSense_ignitionFit") {
    ign <- params(sim)[[module]]
    return(fireSenseUtils::fitDataNeeded(if (is.null(ign)) NA else fireSenseUtils::moduleDoFit(ign, module)))
  }
  fireSenseUtils::fitDataNeeded(fireSenseUtils::moduleDoFit(P(sim), SpaDES.core::currentModule(sim)), SpaDES.core::paramCheckOtherMods(sim, "heldOutFold"),
                                params(sim)[[module]][["mode"]])
}

#' Prepare the covariates and formula for the escape part of fireSense_ignitionFit
#'
#' Adds to the ignition covariates the number of escapes: ignitions that became a fire polygon
#' (`spreadFirePolys`, the fires the spread model is fitted to) of at least `escapeSizeHa` and larger than one
#' `flammableRTMs` pixel, one per polygon, that start in the core: the points of `ignitionFirePoints` with
#' `escaped` (`fireSenseUtils::escapeIgnitionPoints()`). Needs `prepare_IgnitionFit()` to have run.
#'
#' @param sim a `simList`.
#' @return the `simList`, invisibly, with `fireSense_escapeCovariates` and `fireSense_escapeFormula`.
prepare_EscapeFit <- function(sim) {

  if (is.null(sim$fireSense_ignitionCovariates)) {
    ## the datasets are essentially the same, with one column difference
    stop("Please include ignitionFit in parameter 'whichModulesToPrepare' if preparing escape data")
  }

  if (is.null(sim$spreadFirePolys)) {
    stop("escapes are the ignitions that became a fire polygon: prepEscapeFitData needs firePolys")
  }
  ## the escapes among the core ignition points that `prepare_IgnitionFit()` made (`escaped`)
  escapes <- sim$ignitionFirePoints[sim$ignitionFirePoints$escaped, ]

  ## make a template aggregated raster - values are irrelevant, only need pixelID
  aggregatedRas <- terra::aggregate(sim$historicalClimateRasters[[1]][[1]],
                                    fact = P(sim)$igAggFactor, fun = mean) |>
    Cache(.functionName = "aggregate_historicalClimateRasters_forTemplate")

  if (is(escapes, "SpatVector")) {
    escapesOrig <- escapes
    coords <- pointCoords(escapesOrig)
  } else {
    escapes <- sf::st_as_sf(escapes)
    coords <- pointCoords(escapes)
  }
  escapeCells <- cellFromXY(aggregatedRas, coords)
  escapeDT <- as.data.table(escapes)
  setnames(escapeDT, "YEAR", fireSenseUtils::yearTxt)
  escapeDT[, pixelID := escapeCells]
  escapeDT <- escapeDT[, .(year, pixelID)]
  escapeDT <- escapeDT[, .(escapes = .N), .(year, pixelID)]
  escapeDT[, year := as.numeric(year)]
  escapeDT <- escapeDT[sim$fireSense_ignitionCovariates, on = c("pixelID", fireSenseUtils::yearTxt)]
  escapeDT[is.na(escapes), escapes := 0]

  escapeVars <- names(escapeDT)[!names(escapeDT) %in% c(fireSenseUtils::yearTxt, "pixelID", "escapes",
                                                        sim$climateVariablesForFire$ignition,
                                                        "ignitions", fireSenseUtils::coreFractionTxt, ranEffsLabel)]

  interactionsDF <- as.data.table(expand.grid(escapeVars, sim$climateVariablesForFire$ignition))
  interactionsDF[, interaction := do.call(paste, c(.SD, sep = ":")), .SDcols = names(interactionsDF)]
  interactions <- interactionsDF$interaction

  ## sanity check for base::abbreviate
  if (!length(unique(interactions)) == length(escapeVars) * length(sim$climateVariablesForFire$ignition)) {
    warning("automated escape formula construction needs review")
  }
  if (is.null(sim$fireSense_escapeFormula)) {
    sim$fireSense_escapeFormula <- paste0("cbind(escapes, ignitions - escapes) ~ ",
                                          paste0("(1|", ranEffsLabel, ")"), " + ",
                                          paste0(interactions, collapse = " + "))
  }

  if (any(escapeDT$escapes > escapeDT$ignitions)) {
    stop("issue with escapes outnumbering ignitions in a pixel - contact module creators")
  }
  sim$fireSense_escapeCovariates <- escapeDT

  return(invisible(sim))
}

#' Free memory held in `mod`
#'
#' @param sim a `simList`.
#' @return the `simList`, invisibly.
cleanUpMod <- function(sim) {
  mod$firePolysForAge <- NULL
  mod$fireSenseVegData <- NULL

  return(invisible(sim))
}

#' Placeholder for the `plotAndMessage` event; does nothing
#'
#' @param sim a `simList`.
#' @return the `simList`, invisibly.
plotAndMessage <- function(sim) {
  ## TODO: this could plot the ignition/spread covariates
  return(invisible(sim))
}

#' Build `cohortData`, `pixelGroupMap` and `standAgeMap` for each data year
#'
#' Runs a nested `simInitAndSpades()` of Biomass_borealDataPrep (and Biomass_speciesData, if it is
#' in the project) once per `dataYears`, cached on the inputs and on those modules' code. Missing
#' modules are downloaded to this module's `submodules` folder.
#'
#' @param sim a `simList`.
#' @return the `simList`, with `cohortData<year>`, `pixelGroupMap<year>` and `standAgeMap<year>`
#'   for each data year.
runBorealDP_forCohortData <- function(sim) {
  ## Biomass_species should be only run if it is already used in project
  ## TODO: this should really be specified by the user by a param, which would allow additional mods to be run
  modules <- modules(sim)
  modulesInProject <- list.dirs(modulePath(sim), full.names = TRUE, recursive = FALSE) |> as.list()
  names(modulesInProject) <- modulesInProject
  modulesInProject <- lapply(modulesInProject, basename)
  modules <- modifyList(modules, modulesInProject)

  neededModule <- "Biomass_borealDataPrep"
  if ("Biomass_speciesData" %in% modules) {
    neededModule <- c("Biomass_borealDataPrep", "Biomass_speciesData")
  }

  pathsLocal <- paths(sim)
  if (any(!neededModule %in% modules)) {
    ## NOTE: don't install pkgs mid-stream; use module metadata to declare pkgs for installation
    modulePathLocal <- file.path(modulePath(sim), currentModule(sim), "submodules")
    getModule(paste0("PredictiveEcology/", neededModule, "@development"),
              modulePath = modulePathLocal, overwrite = FALSE)
    pathsLocal$modulePath <- modulePathLocal
  }
  neededYears <- Par$dataYears

  ## The fit deliberately ignores the parent's local ecoregions (`ecoregionLayer`, `ecoregionRst`):
  ## the nested Biomass_borealDataPrep builds its own default ones.
  objsNeeded <- nestedObjsNeeded(ls(sim))
  objsNeeded <- mget(objsNeeded, envir = envir(sim))
  ## simInit applies `objects` after the modules' .inputObjects, so a NULL passed here would
  ## replace what those modules build (e.g. Biomass_speciesData's sppEquiv) with NULL.
  objsNeeded <- objsNeeded[!vapply(objsNeeded, is.null, logical(1))]
  cds <- Map(ny = neededYears, function(ny, objs = objsNeeded) {
    messageColoured(colour = "yellow", "Running Biomass_borealDataPrep for year ", ny)
    messageColoured(colour = "yellow", "  inside fireSense_dataPrepFit to estimate cohortData", ny)
    yrChar <- names(sim$rstLCCs)
    yrChar <- grep(ny, yrChar, value = TRUE)
    rstLCC <- objs[["rstLCCs"]][[yrChar]]
    standAgeMap <- objs[["standAgeMaps"]][[yrChar]]
    objs[["standAgeMaps"]] <- NULL
    objs <- c(objs, 
              "rstLCC" = rstLCC, 
              "standAgeMap" = standAgeMap)
    #now duplicated
    objs[[yrChar]] <- NULL
    objs[["rstLCCs"]] <- NULL
    parms <- list()
    for (nm in neededModule) {
      parms[[nm]] <- P(sim, module = nm)
      parms[[nm]][["dataYear"]] <- ny
      parms[[nm]][["forestedLCCClasses"]] <- P(sim)$forestedLCC
    }
    parms$Biomass_borealDataPrep$exportModels <- "none"
    parms$Biomass_borealDataPrep$.seed <- nestedVegSeed(Par$seedVegInit,
                                                       parms$Biomass_borealDataPrep$.seed)

    # Digest the source code of modules; in case they change
    sourceCodeDig <- moduleCodeDigest(pathsLocal$modulePath, neededModule)

    outNY <- SpaDES.core::simInitAndSpades(paths = pathsLocal,
                                           params = parms,
                                           times = list(start = ny, end = ny),
                                           modules = neededModule,
                                           objects = objs) |>
      Cache(.functionName = paste0("simInitAndSpades_insideFireSenseDataPrepFit", ny),
            omitArgs = "paths",  # paths includes temp files that are always different
            .cacheExtra = sourceCodeDig)
    cohDatObj <- paste0(cohDat, ny)
    pixGrpMap <- paste0(pixGM, ny)
    saObj <- paste0(saMap, ny)
    outNY[[cohDatObj]] <- outNY[[cohDat]]
    outNY[[pixGrpMap]] <- outNY[[pixGM]]
    outNY[[saObj]] <- outNY[[saMap]]
    mget(c(cohDatObj, pixGrpMap, saObj), envir = envir(outNY))
  })
  lapply(cds, function(cd) list2env(cd, envir = envir(sim))) # nolint: vars cohortDatas pixelGroupMaps standAgeMaps
  sim
}

#' Default inputs
#'
#' Builds whatever is not supplied: study areas and templates, `sppEquiv`, land cover and stand age
#' per data year, `cohortDatas` and `pixelGroupMaps` (a nested simulation, see
#' `runBorealDP_forCohortData()`), NBAC fire polygons, NFDB ignition points and the non-forest
#' land cover groups. `historicalClimateRasters` must be supplied.
#'
#' @param sim a `simList`.
#' @return the `simList`, invisibly.
.inputObjects <- function(sim) {
  ## must match Biomass_borealDataPrep's when it is in the simulation; a hindcast runs without it
  ageSources <- SpaDES.core::paramCheckOtherMods(sim, "ageDisturbanceSources", ifSetButDifferent = "error")
  if (!suppliedElsewhere("studyArea", sim)) {
    sim$studyArea <- LandR::randomStudyArea(size = 10000 * 6.25 * 20000)
  }

  mod$dys <- P(sim)$dataYears
  mod$dataYears <- P(sim)$dataYears

  if (!suppliedElsewhere("studyArea_biomassParam", sim)) {
    if (is.null(sim$studyAreaLarge)) {
      if (!is.null(sim$rasterToMatchLarge)) {
        message("Creating studyArea_biomassParam from sim$rasterToMatchLarge")
        sim$studyArea_biomassParam <- terra::as.polygons(sim$rasterToMatchLarge) |> terra::aggregate()
      } else {
        warning("studyArea_biomassParam is not supplied; using studyArea, which is likely wrong as ",
                "several modules in the Biomass_** family expect studyArea_biomassParam to be from ",
                "the ***Large family of rasterToMatchLarge/studyAreaLarge")
        sim$studyArea_biomassParam <- sim$studyArea
      }
    } else {
      warning("please replace studyAreaLarge with studyArea_biomassParam")
      sim$studyArea_biomassParam <- sim$studyAreaLarge
    }
  }

  ## suppliedElsewhere() is TRUE whenever another module declares sppEquiv as an output, even
  ## when that module has not run yet and sim$sppEquiv is still NULL, so also build it when there
  ## is NO table. A table with zero rows is not "no table": fireSense_ELFs supplies one for an ELF
  ## with no tree species, and that must not be rebuilt here.
  if (!suppliedElsewhere("sppEquiv", sim, where = c("user", "initEvent")) || is.null(sim$sppEquiv)) {
    ## the same table fireSense_ELFs uses: no _Spp genus entries, only species with LANDIS
    ## traits, Engelmann spruce merged into Pice_eng
    sim$sppEquiv <- LandR::speciesInStudyArea(studyArea = sim$studyArea, sppEquivCol = Par$sppEquivCol,
                                              dPath = inputPath(sim))$sppEquiv
  }

  SpaDES.core::paramCheckOtherMods(sim, paramToCheck = "sppEquivCol")

  if (is.null(P(sim)$.studyAreaName) || is.na(P(sim)$.studyAreaName))
    P(sim)$.studyAreaName <- studyAreaName(sim$studyArea, notSupplied = ".studyAreaName")
  cacheTags <- c(currentModule(sim), P(sim)$.studyAreaName)
  dPath <- asPath(inputPath(sim), 1)
  message(currentModule(sim), ": using dataPath '", dPath, "'.")

  if (!suppliedElsewhere("rasterToMatch", sim)) {
    sim$rasterToMatch <-
      {
        LandR::prepInputs_SCANFI_LCC_FAO(year = 2020,
                                         destinationPath = dPath,
                                         to = sim$studyArea) |>
          terra::aggregate(fact = 240/30)
      } |>
      Cache(.functionName = "prepInputs_rasterToMatch")
  }

  if (!suppliedElsewhere("rasterToMatch_biomassParam", sim)) {
    if (!is.null(sim$rasterToMatchLarge)) {
      warning("please use rasterToMatch_biomassParam in place of rasterToMatchLarge")
      sim$rasterToMatch_biomassParam <- sim$rasterToMatchLarge
    } else {
      sim$rasterToMatch_biomassParam <- sim$rasterToMatch
      sim$rasterToMatchLarge <- sim$rasterToMatch # needed for Biomass_speciesData
    }
  }

  ## Climate variables for the fire models (R/fireClimateVariables.R): the default here, unless supplied.
  ## `climateVariables` follows from them, so canClimateData prepares exactly these layers.
  if (!suppliedElsewhere("climateVariablesForFire", sim, where = c("sim", "user"))) {
    sim$climateVariablesForFire <- defaultClimateVariablesForFire
  }
  if (!suppliedElsewhere("climateVariables", sim, where = c("sim", "user"))) {
    sim$climateVariables <- fireClimateLayers(
      withSpreadCandidates(sim$climateVariablesForFire, P(sim)$spreadClimateCandidates),
      historicalYears = P(sim)$fireYears, projectedYears = canClimateProjectedYears(sim))
  }
  ## the rest of the module names climate layers without underscores ("CMDsm")
  sim$climateVariablesForFire <- lapply(sim$climateVariablesForFire, function(v) gsub("_", "", v))

  doRstLCCs <- !suppliedElsewhere("rstLCCs", sim)
  doStandAgeMaps <- !suppliedElsewhere("standAgeMaps", sim)

  dyChars <- paste0(fireSenseUtils::yearTxt, mod$dys)
  outs <- Map(dyChar = dyChars, dy = mod$dys, function(dyChar, dy) {
    if (doRstLCCs) {
      #use a threshold to to assign non-flammable cover (e.g. if < 10% flammable cover)
      opts11 <- options(reproducible.prepInputsUrlTiles = FALSE)
      on.exit(options(opts11))
      LCC <- fireSenseUtils::makeFireSenseLCC(
        neededYear = dy,
        writeTo = .suffix("rstLCC.tif",
                          paste0(dy, "_", P(sim)$.studyAreaName)),
        destinationPath = inputPath(sim),
        maskTo = sim$studyArea_biomassParam,
        to = sim$rasterToMatch_biomassParam,
        nonflammableLCC = P(sim)$nonflammableLCC,
        flammabilityThreshold = P(sim)$flammabilityThreshold,
        scanfiVersion = P(sim)$scanfiVersion) |>
        Cache(userTags = c("makeFireSenseLCC", dy),
              .functionName = paste0("makeFireSenseLCC", dy),
              ## Cache digests only makeFireSenseLCC's own code, so the functions it CALLS must be named
              ## here. Which ones depends on lccSource, a run-time option, so ask rather than list.
              .cacheExtra = fireSenseUtils::makeFireSenseLCCDeps())
    }
    
    if (doStandAgeMaps) {
      ## the last stand-replacing disturbance that resets age (ageDisturbanceSources);
      ## NULL: prepInputsStandAgeMap() reads the NFDB fires itself, as before
      bbdp <- params(sim)$Biomass_borealDataPrep
      distYear <- if (!identical(ageSources, "NFDB")) {
        LandR::prepInputsDisturbanceYear(rasterToMatch = sim$rasterToMatch_biomassParam, latestYear = dy,
                                         destinationPath = dPath, sources = ageSources,
                                         earliestYear = if (is.null(bbdp$earliestFireYear)) 1950L else bbdp$earliestFireYear) |>
          Cache(omitArgs = "destinationPath", .functionName = paste0("prepInputsDisturbanceYear", dy),
                userTags = c(cacheTags, "prepInputsDisturbanceYear"),
                ## Cache digests only prepInputsDisturbanceYear's own code; the rule is this function
                .cacheExtra = list(LandR::disturbancesByYear, LandR::lastDisturbanceYear))
      }
      standAgeMap <- prepInputsStandAgeMap(rasterToMatch = sim$rasterToMatch_biomassParam,
                                           destinationPath = dPath,
                                           dataYear = dy, firePerimeters = distYear) |>
        Cache(.functionName = paste0("prepInputsStandAgeMap", dy),
              userTags = c(cacheTags, "prepInputsStandAgeMap"),
              ## Cache digests only prepInputsStandAgeMap's own code; it adjusts ages in fires with this function
              .cacheExtra = list(LandR::replaceAgeInFires))
    } else {
      standAgeMap <- sim$standAgeMaps[[dyChar]]
    }
    
    ## land cover only when it was built here: a supplied rstLCCs (and its propFlammables) stays as it is
    out <- list(standAgeMaps = standAgeMap)
    if (doRstLCCs) {
      out$rstLCCs <- LCC$lcc
      out$propFlammables <- LCC$flammableProp
    }
    return(out)
  })
  outsRev <- Require::invertList(outs)
  list2env(outsRev, envir = envir(sim)) # nolint: vars standAgeMaps propFlammables rstLCCs

  ## every stand-replacing disturbance by year, for youngAge, from the records the stand ages use
  if (!suppliedElsewhere("disturbancePixelsByYear", sim) && !identical(ageSources, "NFDB")) {
    bbdp <- params(sim)$Biomass_borealDataPrep
    sim$disturbancePixelsByYear <- LandR::prepInputsDisturbanceYear(
      rasterToMatch = sim$rasterToMatch, latestYear = max(P(sim)$fireYears), destinationPath = dPath,
      sources = ageSources, earliestYear = if (is.null(bbdp$earliestFireYear)) 1950L else bbdp$earliestFireYear, byYear = TRUE) |>
      Cache(omitArgs = "destinationPath", .functionName = "prepInputsDisturbanceYear_byYear",
            userTags = c(cacheTags, "disturbancePixelsByYear"),
            .cacheExtra = list(LandR::disturbancesByYear))
  }
  
  mod$dyChars <- sapply(mod$dys, function(dy) grep(dy, names(sim$rstLCCs), value = TRUE))
  
  if (!all(suppliedElsewhere("cohortDatas", sim),
           suppliedElsewhere("pixelGroupMaps", sim)
  )) {
    ## This runs simInitAndSpades if needed
    sim <- runBorealDP_forCohortData(sim)
    objsHere <- c(cohDat, pixGM)
    for (nam in objsHere) {
      namPlural <- paste0(nam, "s")
      # This next line puts them in the ascending order
      cdnames <- sapply(mod$dys, function(dy) grep(paste0(nam, dy), names(sim), value = TRUE))
      sim[[namPlural]] <- mget(cdnames, envir(sim)) # nolint: vars cohortDatas pixelGroupMaps # nolint: unresolved_accessor
      names(sim[[namPlural]]) <- mod$dyChars # nolint: unresolved_accessor
      rm(list = cdnames, envir = envir(sim))
    }
  }

  if (!P(sim)$useRasterizedFireForSpread) {
    if (!suppliedElsewhere("firePolys", sim) | !suppliedElsewhere("firePolysForAge", sim)) {
      ## don't want to needlessly postProcess the same firePolys objects

      fireYears <- c(min(P(sim)$fireYears - P(sim)$cutoffForYoungAge):max(P(sim)$fireYears))
      ## the newest NBAC release; the shapefile's name carries the release, so it keys the Cache
      nbacShp <- fireRecordShapefile(fireSenseUtils::latestNBACUrl(), destinationPath = dPath)
      allFirePolys <- firePolysByYear(
        shp = nbacShp,
        years = fireYears,
        studyArea = postProcessTo(sim$studyArea, projectTo = sim$rasterToMatch)) |>
        Cache(omitArgs = "shp", .cacheExtra = basename(nbacShp),
              userTags = c(cacheTags, "firePolys", paste0(fireYears, collapse = ":")))
    }
    if (anyPlotting(Par$.plots)) {
      fp <- allFirePolys[!sapply(allFirePolys, is.null)]
      yrsDone <- names(fp)
      Map(nam = yrsDone, function(nam) {
        r <- sim$rasterToMatch
        wh <- r[] > 0
        # force the scale on the individual layers to be 1:2; must do the rtm colors larger so that they always plot
        r[wh] <- 2
        p <- rasterize(allFirePolys[[nam]], sim$rasterToMatch)
        r[p[] > 0] <- p[p[] > 0 ]
        r
      }) |>
        terra::rast() |>
        Plots(
          .plotInitialTime = NULL, # needs to be NULL or else won't do it
          maxnl = length(fp),
          legend = FALSE,
          maxcell = 1e6, zlim = c(1, 2), col = c("red", "grey"),
          deviceArgs = list(width = 11, height = 8, units = "in", res = 300),
          filename = "Historical Fire Maps",
          ## keyed on the fire polygons' cache tags, checked before the maps are built: only
          ##   plot if they changed; a hit still adds the figure to outputs(sim)
          useCache = TRUE, .cacheExtra = attr(allFirePolys, "tags"))
    }

    if (!suppliedElsewhere("firePolys", sim)) {
      sim$firePolys <- allFirePolys[names(allFirePolys) %in% paste0(fireSenseUtils::yearTxt, P(sim)$fireYears)]
      if (sum(lengths(sim$firePolys)) == 0) {
        stop("There are no fires in this study area during these years:\n",
                paste(paste0(fireSenseUtils::yearTxt, P(sim)$fireYears), collapse = ", "))
      }
    }

    if (!suppliedElsewhere("firePolysForAge", sim)) {
      sim$firePolysForAge <- allFirePolys
    }

    if (!suppliedElsewhere("spreadFirePoints", sim)) {
      message("... preparing polyCentroids")
      centerFun <- function(x) {
        if (is.null(x)) {
          return(NULL)
        } else {
          cent <- terra::centroids(x)
          return(cent)
        }
      }

      sim$spreadFirePoints <- suppressWarnings(lapply(sim$firePolys, centerFun))

      names(sim$spreadFirePoints) <- names(sim$firePolys)
    }

    if (all(!is.null(sim$spreadFirePoints), !is.null(sim$firePolys))) {
      ## may be NULL if passed by objects - add to Init?
      ## this is necessary because centroids may be fewer than fires if fire polys were small
      min1Fire <- lapply(sim$spreadFirePoints, length) > 0
      sim$spreadFirePoints <- sim$spreadFirePoints[min1Fire]
      sim$firePolys <- sim$firePolys[min1Fire]
    }

    if (length(sim$firePolys) != length(sim$spreadFirePoints)) {
      stop("mismatched years between firePolys and firePoints")
      ## TODO: need to implement a better approach that matches each year's IDS
      ## these are mostly edge cases if a user passes only one of spreadFirePoints/firePolys
    }
  }

  if (!suppliedElsewhere("ignitionFirePoints", sim)) {
    ## the URL is the same for every NFDB release; the shapefile's name carries the release, so it keys the Cache
    nfdbShp <- fireRecordShapefile(
      "https://cwfis.cfs.nrcan.gc.ca/downloads/nfdb/fire_pnt/current_version/NFDB_point_shp.zip",
      destinationPath = dPath)
    sim$ignitionFirePoints <- nfdbFirePointsOfCauses(
      shp = nfdbShp,
      studyArea = sim$studyArea,
      years = P(sim)$fireYears,
      causes = P(sim)$fireCauses) |>
      Cache(omitArgs = "shp", .cacheExtra = list(basename(nfdbShp), nfdbFirePoints, modelledFires, prescribedFires, dropRepeatedFirePoints),
            userTags = c("ignitionFirePoints", P(sim)$.studyAreaName)) |>
      postProcessTo(projectTo = sim$rasterToMatch)
    if (nrow(sim$ignitionFirePoints) == 0) {
      stop("no NFDB fire points of the wanted `fireCauses` in the study area during fireYears")
    }
  }

  if (!suppliedElsewhere("historicalClimateRasters", sim)) {
    stop("please supply sim$historicalClimateRasters")
  }

  if (P(sim)$useRasterizedFireForSpread) {
    if (!suppliedElsewhere("historicalFireRaster", sim)) {
      sim$historicalFireRaster <- prepInputs(url = extractURL("historicalFireRaster", sim),
                                             rasterToMatch = sim$rasterToMatch,
                                             destinationPath = dPath,
                                             studyArea = sim$studyArea,
                                             method = "near", ## only use near or ngb; bilinear is wrong!
                                             filename2 = paste0("wildfire_", P(sim)$.studyAreaName, ".tif")) |>
        Cache(userTags = c("historicalFireRaster", P(sim)$.studyAreaName))
    }
  }

  if (!suppliedElsewhere("nonForestedLCCGroups", sim)) {
    # Compare in CODE space: `nonflammableLCC` and `forestedLCC` are land-cover
    # codes, but freq() on a categorical raster (makeFireSenseLCC() attaches the
    # SCANFI levels) returns the LABELS, so drop the levels first.
    rstLCC <- terra::rast(sim$rstLCCs)
    if (any(terra::is.factor(rstLCC))) {
      rstLCC <- terra::deepcopy(rstLCC)
      levels(rstLCC) <- NULL
    }
    vals <- freq(rstLCC)
    forestOrNonFlamm <- sort(unique(c(Par$nonflammableLCC, Par$forestedLCC)))
    sim$nonForestedLCCGroups <- list(nf = sort(setdiff(unique(vals$value), forestOrNonFlamm)))
    ## TODO: consider moving this to init - and checking if unsupplied
  }

  if (!suppliedElsewhere("missingLCCgroup", sim)) {
    sim$missingLCCgroup <- names(sim$nonForestedLCCGroups)[1]
  }

  if (!suppliedElsewhere("spreadFitAdditionalColNames")) {
    sim$spreadFitAdditionalColNames <- fireSenseUtils::spreadFitAdditionalColNamesTxt
  }

  return(invisible(sim))
}

youngAgeTxt <- fireSenseUtils::youngAgeTxt
ranEffsLabel <- fireSenseUtils::yearTxt
cohDat <- "cohortData"
pixGM <- "pixelGroupMap"
saMap <- "standAgeMap"

#' The data year whose vegetation each fire year uses
#'
#' A satellite vegetation year already shows part of that year's fires, so a fit pairs a fire year with
#' the vegetation of an earlier data year. This is the one place the module states that rule, by
#' `fireSenseUtils::dataYearBefore()` (the rule the spread objective reads the tables by); prediction
#' keeps `fireSenseUtils::dataYearFor()`'s "not after".
#'
#' @param dataYears increasing integer years with vegetation data.
#' @param fireYears integer years of fire records.
#' @return integer, per fire year the latest of `dataYears` strictly before it (`NA` if none).
vegetationDataYear <- function(dataYears, fireYears) {
  fireSenseUtils::dataYearBefore(dataYears, fireYears)
}

#' Group fire years by the data year whose vegetation they use
#'
#' Each fire year belongs to the latest data year strictly before it ([vegetationDataYear()], the
#' rule every match of a fire year to a data year uses). Stops if a fire year is not after the first
#' data year, or if a data year gets no fire years.
#'
#' @param dataYears increasing integer years with vegetation data.
#' @param fireYears integer years of fire records.
#' @param minmaxOnly if `TRUE`, return only the first and last fire year of each group.
#' @return list with one integer vector per data year, named by it.
yearGroups <- function(dataYears, fireYears, minmaxOnly = TRUE) {
  tooEarly <- fireYears <= dataYears[1]
  if (any(tooEarly)) {
    stop("fireYears must all be after the first of dataYears (", dataYears[1], "), whose vegetation already ",
         "shows that year's fires; remove ", paste(fireYears[tooEarly], collapse = ", "), " from fireYears")
  }
  ageGroups <- split(fireYears, factor(vegetationDataYear(dataYears, fireYears), levels = dataYears))
  empty <- lengths(ageGroups) == 0
  if (any(empty)) {
    stop("dataYears with no fireYears before the next dataYear: ", paste(dataYears[empty], collapse = ", "))
  }
  if (isTRUE(minmaxOnly))
    ageGroups <- Map(ag = ageGroups, function(ag) c(min(ag), max(ag)))
  ageGroups
}

#' Stop when the climate rasters do not cover every requested fire year
#'
#' Deliberately not a warning plus truncation: that would fit a different window than the one
#' requested, with nothing in the results to say so.
#'
#' @param allYearsVect character, the requested fire years as `year<year>`.
#' @param whAvailable logical, same length: is there climate for that year?
#' @return `allYearsVect`, invisibly, if all are available; otherwise an error naming the missing years.
checkClimateYears <- function(allYearsVect, whAvailable) {
  if (all(whAvailable))
    return(invisible(allYearsVect))
  missingYears <- gsub(fireSenseUtils::yearTxt, "", allYearsVect[!whAvailable])
  stop("sim$historicalClimateRasters has no climate for ", sum(!whAvailable), " of the ",
       length(allYearsVect), " requested fireYears: ", paste(missingYears, collapse = ", "),
       "\nEither supply climate for those years or set P(sim)$fireYears to a window the ",
       "climate data covers. It is NOT truncated automatically: that would silently fit a ",
       "different window than the one requested.")
}

#' Join fire buffers to the vegetation of their data year
#'
#' @param fireBufferedListDT list of data.tables of `pixelID`, `ids` and `buffer`, named `year<year>`.
#' @param vegData data.table of fuel covariates by `pixelID` and `year` (the data year, as
#'   character). Modified by reference: `year` becomes integer.
#' @param allYears list of `year<year>` fire years, named by data year, as from `yearGroups()`.
#' @return data.table with one row per buffered pixel and fire year (`fireYear`), with the
#'   covariates of that fire year's data year only.
joinFireBuffersToVeg <- function(fireBufferedListDT, vegData, allYears) {
  vegData[, year := gsub(fireSenseUtils::yearTxt, "", year) |> as.integer()]
  indices <- Map(yrs = allYears, dataYear = as.integer(names(allYears)), function(yrs, dataYear) {
    dt <- rbindlist(fireBufferedListDT[yrs], idcol = "fireYear")
    dt2 <- dt[vegData[year == dataYear], on = c("pixelID")]
    dt2[!is.na(buffer)]
  })
  rbindlist(indices)
}

#' Coordinates of points, for `terra::cellFromXY()`
#'
#' @param points `SpatVector` or `sf` points.
#' @return two-column matrix of x and y, also for a single point (hence `drop = FALSE`:
#'   `cellFromXY()` rejects a plain vector).
pointCoords <- function(points) {
  if (is(points, "SpatVector")) {
    terra::geom(points)[, c("x", "y"), drop = FALSE]
  } else {
    sf::st_coordinates(points)
  }
}

#' Project points to the study area's CRS, if needed, and drop those outside it
#'
#' `prepare_IgnitionFit()` asserts that every ignition point is within the study area, so the
#' clip is unconditional and against the polygon, not the `rasterToMatch` rectangle.
#'
#' @param points `SpatVector` or `sf` points.
#' @param studyAreaUnion single study area polygon (`SpatVector` or `sf`).
#' @return the points inside `studyAreaUnion`, in its CRS.
clipPointsToStudyArea <- function(points, studyAreaUnion) {
  if (!terra::same.crs(points, studyAreaUnion)) {
    points <- projectTo(points, terra::crs(studyAreaUnion))
  }
  maskTo(points, studyAreaUnion)
}

#' Digest of the code of modules, for a Cache key that changes when that code does
#'
#' @param modulePath directory containing the modules.
#' @param modules character, module names.
#' @return digest of each module's `.R` file and the files in its `R/` folder. The paths must be
#'   full (`full.names = TRUE`): the digest of a bare file name does not read the file.
moduleCodeDigest <- function(modulePath, modules) {
  outerDirs <- file.path(modulePath, modules)
  files <- dir(c(outerDirs, file.path(outerDirs, "R")), pattern = "\\.R$", full.names = TRUE)
  .robustDigest(asPath(files))
}
