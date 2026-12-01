#' Every fire, as the pixels burned in each year
#'
#' All fires, not only those being fitted, because any of them resets `youngAge`. From
#' `disturbancePixelsByYear` when there is one (fire and harvest, the records the stand ages use), else
#' `historicalFireRaster` when supplied (as `fireSenseUtils::makeTSD()` does), otherwise `firePolysForAge`.
#'
#' @param sim a `simList` with `disturbancePixelsByYear`, `firePolysForAge` or `historicalFireRaster`, and
#'   `flammableRTMs`.
#' @return list named by year of integer `pixelID`s, see `fireSenseUtils::firePixelsByYear()`.
allFirePixelsByYear <- function(sim) {
  if (!is.null(sim$disturbancePixelsByYear)) return(sim$disturbancePixelsByYear)
  fireSenseUtils::firePixelsByYear(firePolys = sim$firePolysForAge, fireRaster = sim$historicalFireRaster,
                                   template = sim$flammableRTMs[[1]])
}

#' Add `youngAge` to each fire year's annual table
#'
#' @param annualCovariates list named by data year of lists named `year<year>` of data.tables with
#'   `pixelID`, as `prepare_SpreadFit()` builds them. The tables are changed by reference.
#' @param tsds list named `year<dataYear>` of `SpatRaster`s, time since disturbance at each data year.
#' @param firePixelsByYear see `allFirePixelsByYear()`.
#' @param cutoffForYoungAge numeric.
#' @return `annualCovariates`, each table with a `youngAge` column (0/1), from
#'   `fireSenseUtils::youngAgeAtYear()`.
addAnnualYoungAge <- function(annualCovariates, tsds, firePixelsByYear, cutoffForYoungAge) {
  for (dy in names(annualCovariates)) {
    dataYear <- as.integer(gsub("[^0-9]", "", dy))
    ras <- tsds[[paste0(fireSenseUtils::yearTxt, dataYear)]]
    tsd <- fireSenseUtils::tsdTable(ras)
    for (yrChar in names(annualCovariates[[dy]])) {
      x <- annualCovariates[[dy]][[yrChar]]
      data.table::set(x, NULL, fireSenseUtils::youngAgeTxt,
                      fireSenseUtils::youngAgeAtYear(tsd, dataYear = dataYear,
                                                     year = as.integer(gsub("[^0-9]", "", yrChar)),
                                                     firePixelsByYear = firePixelsByYear,
                                                     cutoffForYoungAge = cutoffForYoungAge,
                                                     pixelID = x$pixelID))
    }
  }
  annualCovariates
}

#' The year of each pixel's last disturbance at or before a data year, for `fireSenseUtils::makeTSD()`
#'
#' @param sim a `simList`; uses `disturbancePixelsByYear` (on `rasterToMatch`) when there is one.
#' @param year the data year.
#' @return a `SpatRaster` on `rasterToMatch` of disturbance years (`NA`: none), from `disturbancePixelsByYear`;
#'   else `historicalFireRaster` (which may be `NULL`, and then `makeTSD()` uses `firePolysForAge`).
disturbanceYearRaster <- function(sim, year) {
  if (is.null(sim$disturbancePixelsByYear)) return(sim$historicalFireRaster)
  terra::rast(sim$rasterToMatch,
              vals = LandR::lastDisturbanceYear(terra::ncell(sim$rasterToMatch), year, sim$disturbancePixelsByYear))
}
