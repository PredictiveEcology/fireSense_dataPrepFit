## `skipUnusedFitPrep`: a job that only predicts from the ledger's fits makes only the spread FIRE data
## (`prepSpreadFitFireData`), not the spread covariates. The ignition and escape data are made as in a full run,
## from the same fire data, so `ignitionFirePoints` and `fireSense_escapeCovariates` are the same.

bothFits <- c("fireSense_ignitionFit", "fireSense_spreadFit")
all4 <- c("prepSpreadFitData", "prepIgnitionFitData", "prepEscapeFitData")
fireOnly <- c("prepSpreadFitFireData", "prepIgnitionFitData", "prepEscapeFitData")

## a simList with this module current, `doFit` as given, and optionally a spreadFit with its own parameters
prepSim <- function(doFit = FALSE, heldOutFold = NA, spreadFit = NULL, skip = TRUE, ignitionFit = NULL) {
  sim <- suppressMessages(SpaDES.core::simInit())
  sim@params <- list(fireSense_dataPrepFit = list(doFit = doFit, heldOutFold = heldOutFold,
                                                  skipUnusedFitPrep = skip))
  if (!is.null(spreadFit)) sim@params$fireSense_spreadFit <- c(list(skipUnusedFitPrep = skip, doFit = doFit), spreadFit)
  if (!is.null(ignitionFit)) sim@params$fireSense_ignitionFit <- ignitionFit
  sim@current <- data.table::data.table(moduleName = "fireSense_dataPrepFit")
  sim
}
scheduled <- function(sim) prepEventsToSchedule(bothFits, fitPrepNeeded(sim), fitPrepNeeded(sim, "fireSense_ignitionFit"))

test_that("by default every prep event is scheduled, as before", {
  expect_identical(scheduled(prepSim(FALSE, skip = FALSE)), all4)
})

test_that("skipUnusedFitPrep: a predict-only job makes the fire data, not the spread covariates", {
  expect_identical(scheduled(prepSim(FALSE)), fireOnly)
  expect_identical(scheduled(prepSim(FALSE, spreadFit = list(mode = "fit", heldOutFold = NA))), fireOnly)
})

test_that("skipUnusedFitPrep: a job that may fit, validate, profile or hold out a fold prepares everything", {
  expect_identical(scheduled(prepSim(TRUE)), all4)
  expect_identical(scheduled(prepSim(NA)), all4)                 # the ledgers decide: not known here
  expect_identical(scheduled(prepSim(FALSE, heldOutFold = 2L)), all4)
  expect_identical(scheduled(prepSim(FALSE, spreadFit = list(mode = c("fit", "validate")))), all4)
  expect_identical(scheduled(prepSim(FALSE, spreadFit = list(mode = "profile"))), all4)
})

test_that("skipUnusedFitPrep: the ignition and escape prep follows fireSense_ignitionFit's own doFit", {
  ## ignitionFit reuses its ledger fit: no ignition or escape data, hence no fire data either
  expect_length(scheduled(prepSim(FALSE, ignitionFit = list(doFit = FALSE))), 0L)
  expect_identical(scheduled(prepSim(TRUE, ignitionFit = list(doFit = TRUE))), all4)
  expect_identical(scheduled(prepSim(NA, ignitionFit = list(doFit = NA))), all4)
  expect_identical(scheduled(prepSim(FALSE)), fireOnly)          # ignitionFit's doFit unset: its default is NA
  expect_identical(scheduled(prepSim(FALSE, ignitionFit = list(refitExisting = TRUE))), fireOnly)
  ## a held-out fold and the spread mode are the spread fit's: they do not make the ignition fit read its data
  expect_identical(scheduled(prepSim(FALSE, heldOutFold = 1L, ignitionFit = list(doFit = FALSE))),
                   "prepSpreadFitData")
  expect_identical(scheduled(prepSim(FALSE, spreadFit = list(mode = "validate"), ignitionFit = list(doFit = FALSE))),
                   "prepSpreadFitData")
  ## not skipping: unchanged
  expect_identical(scheduled(prepSim(FALSE, skip = FALSE, ignitionFit = list(doFit = FALSE))), all4)
})

test_that("the spread and ignition fits can have different doFit (refit one model, read the other's fit)", {
  sp <- list(mode = "fit")
  ## spread read from the ledger, ignition and escape refit: the spread fire data and the ignition and escape data
  expect_identical(scheduled(prepSim(FALSE, spreadFit = sp, ignitionFit = list(doFit = NA))), fireOnly)
  expect_identical(scheduled(prepSim(FALSE, spreadFit = sp, ignitionFit = list(doFit = TRUE))), fireOnly)
  ## spread refit, ignition read from the ledger
  expect_identical(scheduled(prepSim(TRUE, spreadFit = sp, ignitionFit = list(doFit = FALSE))), "prepSpreadFitData")
  ## the spread fit's own doFit must still match this module's: both are the spread model
  sim <- prepSim(FALSE, spreadFit = sp)
  sim@params$fireSense_spreadFit$doFit <- TRUE
  expect_error(fitPrepNeeded(sim))
})

test_that("a project that prepares only the ignition fit and skips its prep schedules nothing", {
  expect_length(prepEventsToSchedule("fireSense_ignitionFit", FALSE, FALSE), 0L)
  expect_length(prepEventsToSchedule(bothFits, TRUE, FALSE), 1L)
})

test_that("a project that prepares only the spread fit schedules nothing when it only predicts", {
  expect_length(prepEventsToSchedule("fireSense_spreadFit", FALSE), 0L)
})

test_that("the modules must agree on skipUnusedFitPrep and doFit", {
  sim <- prepSim(FALSE, spreadFit = list())
  sim@params$fireSense_spreadFit$skipUnusedFitPrep <- FALSE
  expect_error(fitPrepNeeded(sim), "skipUnusedFitPrep")
  sim <- prepSim(FALSE, spreadFit = list())
  sim@params$fireSense_spreadFit$doFit <- NA
  expect_error(fitPrepNeeded(sim), "doFit")
})

## ignitionFirePoints and the escape covariates read the fire data (spreadFirePolys, escapeFireSet) and nothing else
## that only the spread covariates make; the fire half is one function that a full run calls too
test_that("the fire data are made by one function that the full spread prep calls", {
  defs <- moduleDefs()
  expect_true("prepare_SpreadFitFires" %in% all.names(defs[["prepare_SpreadFit"]]))
  expect_false(any(c("prepare_SpreadFitFire_Raster", "prepare_SpreadFitFire_Vector") %in%
                     all.names(defs[["prepare_SpreadFit"]])))
  md <- SpaDES.core::moduleMetadata(module = moduleName, path = modulePath)
  made <- md$outputObjects$objectName[vapply(md$outputObjects$events, function(e) "prepSpreadFitFireData" %in% e,
                                             logical(1))]
  expect_true(all(c("spreadFirePolys", "escapeFireSet") %in% made))
  expect_false(any(c("fireSense_annualSpreadFitCovariates", "fireSense_spreadFormula") %in% made))
})

test_that("prepare_SpreadFitFires runs the raster or the vector builder, as the full run did", {
  for (raster in c(TRUE, FALSE)) {
    sim <- suppressMessages(SpaDES.core::simInit())
    sim@params <- list(fireSense_dataPrepFit = list(useRasterizedFireForSpread = raster))
    sim@current <- data.table::data.table(moduleName = "fireSense_dataPrepFit")
    ran <- character()
    e <- new.env(parent = environment(prepare_SpreadFitFires))
    e$mod <- new.env()
    e$Par <- list(dataYears = 2000, fireYears = 2001:2002)
    e$prepare_SpreadFitFire_Raster <- function(sim) { ran <<- c(ran, "raster"); sim }
    e$prepare_SpreadFitFire_Vector <- function(sim) { ran <<- c(ran, "vector"); sim }
    f <- prepare_SpreadFitFires
    environment(f) <- e
    f(sim)
    expect_identical(ran, if (raster) "raster" else "vector")
    expect_false(is.null(e$mod$allYears))
  }
})
