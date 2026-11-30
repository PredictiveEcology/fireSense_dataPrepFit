## The module's metadata is its public contract: a project using this module binds
## to these object names and classes. Renaming or retyping one breaks every caller,
## which is exactly the class of change the raster -> terra migration makes, so it is
## worth asserting here rather than discovering downstream.
##
## When a change is deliberate, update this file in the same commit and bump the
## module version to match: removed, renamed or retyped is a MAJOR bump.

test_that("module metadata parses", {
  md <- SpaDES.core::moduleMetadata(module = moduleName, path = modulePath)
  expect_type(md, "list")
  expect_identical(md$name, moduleName)
})

test_that("inputs are the expected names and classes", {
  md <- SpaDES.core::moduleMetadata(module = moduleName, path = modulePath)
  inputs <- stats::setNames(md$inputObjects$objectClass, md$inputObjects$objectName)
  expect_identical(
    inputs[order(names(inputs))],
    c(.ELFind                     = "character",
      climateVariables            = "list",
      climateVariablesForFire     = "list",
      cohortDatas                 = "list",
      disturbancePixelsByYear     = "list",
      firePolys                   = "list",
      firePolysForAge             = "list",
      historicalClimateRasters    = "list",
      historicalFireRaster        = "SpatRaster",
      ignitionFirePoints          = "SpatVector",
      missingLCCgroup             = "character",
      nonForestedLCCGroups        = "list",
      pixelGroupMaps              = "list",
      propFlammables              = "list",
      rasterToMatch               = "SpatRaster",
      rasterToMatch_biomassParam  = "SpatRaster",
      rasterToMatchLarge          = "SpatRaster",
      rasterToMatchLargeELF       = "SpatRaster",
      rstLCCs                     = "list",
      sppEquiv                    = "data.table",
      spreadFirePoints            = "list",
      spreadFirePolys             = "list",
      spreadFitAdditionalColNames = "character",
      ## spreadFitPreRun is an output only: as an input it would be in the .inputObjects cache key
      standAgeMaps                = "list",
      studyArea                   = "SpatVector",
      studyArea_biomassParam      = "SpatVector")
  )
})

test_that("outputs are the expected names and classes", {
  md <- SpaDES.core::moduleMetadata(module = moduleName, path = modulePath)
  outputs <- stats::setNames(md$outputObjects$objectClass, md$outputObjects$objectName)
  expect_identical(
    outputs[order(names(outputs))],
    c(climateCurvePars                      = "list",
      climateVariables                       = "list",
      climateVariablesForFire                = "list",
      escapeFireSet                          = "SpatVector",
      fireBufferedListDT                     = "list",
      fireSense_annualSpreadFitCovariates    = "list",
      fireSense_escapeCovariates             = "data.table",
      fireSense_escapeFormula                = "character",
      fireSense_ignitionCovariates           = "data.table",
      fireSense_nonAnnualSpreadFitCovariates = "list",
      fireSense_spreadFitCorePixels          = "integer",
      fireSense_spreadFormula                = "character",
      flammableRTM                           = "SpatRaster",
      flammableRTMs                          = "list",
      fuelClassRoles                         = "list",
      fuelClassTable                         = "data.table",
      ignitionFirePoints                     = "SpatVector",
      ignitionFitRTM                         = "SpatRaster",
      landcoverDT                            = "data.table",
      landcoverDTs                           = "list",
      lightningMaps                          = "SpatRaster",
      missingLCCgroup                        = "character",
      nonEscapedFireSizesHa                  = "numeric",
      nonForest_timeSinceDisturbance         = "SpatRaster",
      nonForest_timeSinceDisturbances        = "list",
      nonForestedLCCGroups                   = "list",
      propFlammable                          = "SpatRaster",
      rstLCC                                 = "SpatRaster",
      rstLCC_RTM                             = "SpatRaster",
      rstLCCs                                = "list",
      sppColorVect                           = "character",
      sppEquiv                               = "data.table",
      sppNameVector                          = "character",
      spreadClimateSelection                 = "data.table",
      spreadFirePoints                       = "list",
      spreadFirePolys                        = "list",
      spreadFitPreRun                        = "data.frame",
      standAgeMap                            = "SpatRaster",
      studyAreaWithSpreadParams              = "sf")
  )
})

test_that("parameters are the expected names", {
  md <- SpaDES.core::moduleMetadata(module = moduleName, path = modulePath)
  expect_identical(
    sort(md$parameters$paramName),
    sort(c(".neverCache", ".plots", ".studyAreaName",
           ".useCache", ".useCacheArgs", "ageDisturbanceSources", "areaMultiplier", "bufferForFireRaster", "cutoffForYoungAge",
           "dataYears", "doFit", "escapeSizeHa", "estimateFuelClasses", "fireCauses", "fireYears", "flammabilityThreshold",
           "forestedLCC", "fuelClassCol", "fuelCovariates", "heldOutFold", "igAggFactor",
           "minBufferSize", "minBurnableFireSizeHa", "minCovariateProp", "nonflammableLCC",
           "nonForestCanBeYoungAge", "scanfiVersion", "sppEquivCol", "spreadClimateCandidates", "spreadFitFilename",
           "spreadFitGoogleDriveFolder", "saveFitTables", "skipUnusedFitPrep", "spreadClimateCurve", "spreadClimateSplit", "spreadCovariates", "spreadInteractions", "spreadIntercept", "targetFuelClasses",
           "useRasterizedFireForSpread", "seedVegInit", "wholeLandscapeSpreadCovariates", "whichModulesToPrepare"))
  )
  ## a new user sees the plots; the tests set .plots = NA (helper-dataPrepBuild.R)
  expect_identical(md$parameters$default[[which(md$parameters$paramName == ".plots")]], "screen")
})

test_that("every object .inputObjects() assigns is a declared input", {
  ## SpaDES restores only a module's declared inputs from a cached `.inputObjects`. An object assigned there
  ## but declared only as an output vanishes on a cache hit: that is how canClimateData got NULL
  ## `climateVariables` on the Mackenzie relaunch (2026-09-23), though the first run had worked.
  md <- SpaDES.core::moduleMetadata(module = moduleName, path = modulePath)
  src <- parse(file.path(modulePath, moduleName, paste0(moduleName, ".R")), keep.source = FALSE)
  io <- Filter(function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
                 identical(as.character(e[[2]]), ".inputObjects"), as.list(src))[[1]][[3]]
  assigned <- character(0)
  walk <- function(e) {
    if (is.call(e)) {
      if (identical(e[[1]], as.name("<-")) && is.call(e[[2]]) && identical(e[[2]][[1]], as.name("$")) &&
          identical(e[[2]][[2]], as.name("sim")))
        assigned <<- c(assigned, as.character(e[[2]][[3]]))
      for (a in as.list(e)[-1]) if (!missing(a)) walk(a)
    }
  }
  walk(io)
  expect_true(length(assigned) > 0)
  expect_setequal(setdiff(unique(assigned), md$inputObjects$objectName), character(0))
})

test_that("the default whichModulesToPrepare is the two fit modules", {
  md <- SpaDES.core::moduleMetadata(module = moduleName, path = modulePath)
  default <- md$parameters$default[[which(md$parameters$paramName == "whichModulesToPrepare")]]
  expect_setequal(default, c("fireSense_ignitionFit", "fireSense_spreadFit"))
})

## spread first (2026-10-25): its fire start points place the ignitions of polygons without an ignition point
test_that("preparing fireSense_ignitionFit schedules the escape event too, after the spread data", {
  expect_identical(prepEventsToSchedule("fireSense_ignitionFit"),
                   c("prepIgnitionFitData", "prepEscapeFitData"))
  expect_identical(prepEventsToSchedule(c("fireSense_ignitionFit", "fireSense_spreadFit")),
                   c("prepSpreadFitData", "prepIgnitionFitData", "prepEscapeFitData"))
  expect_identical(prepEventsToSchedule("fireSense_spreadFit"), "prepSpreadFitData")
})

test_that("the retired fireSense_EscapeFit stops with a message naming fireSense_ignitionFit", {
  expect_error(prepEventsToSchedule(c("fireSense_ignitionFit", "fireSense_EscapeFit")),
               "no longer exists.*fireSense_ignitionFit")
  expect_error(prepEventsToSchedule("nonsense"), "unrecognized module to prepare")
})

## `snow` was listed but never used. SpaDES attaches every reqdPkg, and loading snow runs its .onLoad(),
## whose setDefaultClusterOptions()/addClusterOptions() call seq(along = ...): with the
## warnPartialMatchArgs = TRUE that FireSense projects set, every run printed two
## "partial argument match of 'along' to 'along.with'" warnings. On the search path it also masked
## parallel's cluster functions for unqualified calls.
test_that("reqdPkgs does not attach the unused snow package", {
  md <- SpaDES.core::moduleMetadata(module = moduleName, path = modulePath)
  pkgs <- unlist(md$reqdPkgs)
  expect_false(any(sub("[ (@].*$", "", basename(pkgs)) == "snow"))
})
