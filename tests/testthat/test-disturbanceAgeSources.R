## The per-year stand age maps reset age with the same disturbance records as Biomass_borealDataPrep
## (ageDisturbanceSources), so the fits' vegetation and the simulation's starting vegetation agree. The parameter is
## this module's own (checked against Biomass_borealDataPrep's): a hindcast runs without Biomass_borealDataPrep, and
## simInit drops the parameters of a module that is not loaded, so reading Biomass_borealDataPrep's would give a
## hindcast the default and a youngAge unlike the fit's.

test_that(".inputObjects builds the per-year age maps from this module's ageDisturbanceSources", {
  io <- paste(deparse(moduleDefs()[[".inputObjects"]], width.cutoff = 500L), collapse = "\n")
  expect_match(io, 'ageSources <- SpaDES.core::paramCheckOtherMods(sim, "ageDisturbanceSources", ifSetButDifferent = "error")',
               fixed = TRUE)
  ## anything but the default "NFDB" ("all", or record names) goes to LandR's rule, with those sources
  expect_match(io, '!identical(ageSources, "NFDB")', fixed = TRUE)
  expect_no_match(io, 'identical(ageSources, "all")', fixed = TRUE)
  expect_identical(lengths(regmatches(io, gregexpr("sources = ageSources", io, fixed = TRUE))), 2L)
  expect_no_match(io, "bbdp$ageDisturbanceSources", fixed = TRUE)
  expect_match(io, "LandR::prepInputsDisturbanceYear(rasterToMatch = sim$rasterToMatch_biomassParam, latestYear = dy",
               fixed = TRUE)
  expect_match(io, "dataYear = dy, firePerimeters = distYear)", fixed = TRUE)
})

test_that("youngAge follows disturbancePixelsByYear when there is one", {
  rtm <- terra::rast(nrows = 1, ncols = 4, vals = 1)
  sim <- list(rasterToMatch = rtm, disturbancePixelsByYear = list(`1990` = 1:2, `2005` = 2L),
              firePolysForAge = "not used", historicalFireRaster = NULL)
  expect_identical(allFirePixelsByYear(sim), sim$disturbancePixelsByYear)
  ## the data year's time since disturbance starts from the last disturbance at or before it
  expect_identical(as.integer(terra::values(disturbanceYearRaster(sim, 2000L), mat = FALSE)), c(1990L, 1990L, NA, NA))
  expect_identical(as.integer(terra::values(disturbanceYearRaster(sim, 2010L), mat = FALSE)), c(1990L, 2005L, NA, NA))
  ## without it, as before: historicalFireRaster (NULL here, so makeTSD uses firePolysForAge)
  expect_null(disturbanceYearRaster(list(historicalFireRaster = NULL), 2000L))
  src <- paste(readLines(testthat::test_path("..", "..", "fireSense_dataPrepFit.R")), collapse = "\n")
  expect_match(src, "sim$disturbancePixelsByYear <- LandR::prepInputsDisturbanceYear(", fixed = TRUE)
})
