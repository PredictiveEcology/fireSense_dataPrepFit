## Biomass_borealDataPrep builds the simulation's starting vegetation for its own dataYear from the rstLCC
## and standAgeMap dataPrepBuild hands it. Handing it the last of dataYears gave a hindcast that starts from
## SCANFI 1985 (dataYear 1985) the 2020 stand ages on 1985 biomass and species.

test_that("vegStartYearName picks Biomass_borealDataPrep's dataYear, or the latest data year before it", {
  ages <- list(year1985 = 1L, year1990 = 2L, year2020 = 3L)
  expect_identical(vegStartYearName(ages, 1985L), "year1985")
  expect_identical(vegStartYearName(ages, 1989), "year1985")
  expect_identical(vegStartYearName(ages, 2020L), "year2020")
  expect_identical(vegStartYearName(ages, 2025L), "year2020")
  ## without Biomass_borealDataPrep in the simulation: the last data year, as before
  expect_identical(vegStartYearName(ages, NULL), "year2020")
  expect_identical(vegStartYearName(ages, NA), "year2020")
  expect_error(vegStartYearName(ages, 1980L), "no vegetation data")
})

test_that("dataPrepBuild hands on rstLCC and standAgeMap for that year, set in the uncached Init", {
  defs <- moduleDefs()
  build <- paste(deparse(defs[["dataPrepBuild"]]), collapse = "\n")
  expect_match(build, "vegYear <- vegStartYearName(sim$rstLCCs, mod$vegStartYear)", fixed = TRUE)
  expect_match(build, "sim$rstLCC <- sim$rstLCCs[[vegYear]]", fixed = TRUE)
  expect_match(build, "sim$standAgeMap <- sim$standAgeMaps[[vegYear]]", fixed = TRUE)
  expect_no_match(build, "tail(sim$standAgeMaps", fixed = TRUE)
  ## the cached event's key covers mod$ but not other modules' parameters, so the year is read in Init
  expect_match(paste(deparse(defs[["Init"]]), collapse = "\n"),
               "mod$vegStartYear <- params(sim)$Biomass_borealDataPrep$dataYear", fixed = TRUE)
})
