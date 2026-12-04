---
title: "fireSense_dataPrepFit Manual"
subtitle: "v.1.3.0.9047"
date: "Last updated: 2026-12-04"
output:
  bookdown::html_document2:
    toc: true
    toc_float: true
    theme: sandstone
    number_sections: false
    df_print: paged
    keep_md: yes
editor_options:
  chunk_output_type: console
bibliography: citations/references_fireSense_dataPrepFit.bib
link-citations: true
always_allow_html: true
pkgdown:
  as_is: true
---

# fireSense_dataPrepFit Module

<!-- the following are text references used in captions for LaTeX compatibility -->

(ref:fireSense-dataPrepFit) *fireSense_dataPrepFit*



#### Authors:

Ian Eddy <ian.eddy@nrcan-rncan.gc.ca> [aut, cre], Eliot McIntire <eliot.mcintire@nrcan-rncan.gc.ca> [aut], Alex M Chubaty <achubaty@for-cast.ca> [ctb] <!-- ideally separate authors with new lines, '\n' not working -->

## Module Overview

Prepares the data needed to fit `fireSense_ignitionFit` (ignition and escape) and `fireSense_spreadFit`.

### Module summary

The module combines historical fire records, vegetation, land cover and climate into the covariate tables used to fit the three `fireSense` processes [@Marchal:2017a; @Marchal:2017b; @Marchal:2019]: ignition, escape (an ignition that grows beyond one pixel) and spread.

Vegetation, land cover and stand age are snapshots, one per year in `P(sim)$dataYears` (default 2000, 2010, 2020).
Each year in `P(sim)$fireYears` uses the latest snapshot strictly before it (a year's satellite vegetation already shows part of that year's fires), so every fire year must be after the first data year, and every data year needs at least one fire year.
Climate is annual and is matched to the year of each fire.
Ignition and escape share climate variables (`sim$climateVariablesForFire$ignition`); spread can use others (`$spread`).

By default the module builds its own inputs:

- land cover (`rstLCCs`) with `fireSenseUtils::makeFireSenseLCC()` and stand age with `LandR::prepInputsStandAgeMap()`, per data year;
- `cohortDatas` and `pixelGroupMaps`, by running `Biomass_borealDataPrep` (and `Biomass_speciesData`, if it is in the project) in a nested `simInitAndSpades()` per data year. This is cached. Missing modules are downloaded to this module's `submodules` folder;
- fire polygons from the latest NBAC release, and ignition points (lightning- and natural-caused only) from the current NFDB release.

`historicalClimateRasters` has no default and must be supplied, e.g., by `canClimateData`.
It must cover every fire year; the module stops otherwise.

##### Previous SpreadFit results

At `init`, the module looks in a Google Drive ledger (`P(sim)$spreadFitGoogleDriveFolder`, `P(sim)$spreadFitFilename`) for SpreadFit results that overlap `sim$studyArea`.
If there are any, `sppEquiv`, the fuel classes, the non-forest groups and the spread climate variables are taken from that fit, and fuel classes are not estimated.
`sim$climateVariables` must then be supplied.

##### Fuel classes

If `P(sim)$estimateFuelClasses` is `TRUE`, and the user supplied none of `nonForestedLCCGroups`, `fuelClassTable` or a modified `FuelClass` column in `sppEquiv`, fuel classes are estimated with `fireSenseUtils::assessFuelClasses()`.

Non-forest land cover classes are grouped by their historical propensity to burn, estimated with a GLM, into two groups.

For forest, each species starts as its own fuel class with an *a priori* class, by default an interpretation of the [FBP fuel types](https://cwfis.cfs.nrcan.gc.ca/background/fueltypes/c1) (`LandR::sppEquivalencies_CA$FuelClass`).
A GLM relates the biomass of each species, in pixels where it is present, to whether the pixel burned.
Species are then merged until `P(sim)$targetFuelClasses` (default 5) remain:

1. Abundance is the proportion of forested pixels where the species is more than 10% of the biomass.
2. Rare species (abundance < 5%) are merged with another species of the same *a priori* class, least abundant first. This can leave fewer classes than the target.
3. If there are still too many classes, the next least abundant species are merged, but only with species of the same *a priori* class and the same coefficient sign (or a non-significant one).

::: {.example #of semi-automated fuel classes}
7 species were initially present on the landscape; 2 must be combined to achieve the target 5
in this case, Betu_pap and Popu_tre were combined due to their low abundance (above10PctRelB)
Pice_gla and Pice_eng were combined due as Abie_las was the most abundant. Pice_mar and Pinu_con
were not combined as there were no other species with similar FuelClass values


| species  | coef     | sign     | FuelClass  | Abundance | newFuelClass |
|----------|----------|----------|------------|-----------|--------------|
| Pice_mar | -0.01320 | negative | BlkSprc    | 0.066     | Pice_mar     |
| Pinu_con | 0.00154  | positive | LdJkPine   | 0.625     | Pinu_con     |
| Betu_pap | -0.00170 | negative | PopBrch    | 0.051     | Bt_pa.Pp_tr  |
| Pice_eng | -0.01910 | negative | SprcFrLrch | 0.095     | Pc_en.Pc_gl  |
| Popu_tre | -0.02100 | negative | PopBrch    | 0.223     | Bt_pa.Pp_tr  |
| Pice_gla | -0.00920 | negative | SprcFrLrch | 0.352     | Pc_en.Pc_gl  |
| Abie_las | -0.00630 | negative | SprcFrLrch | 0.560     | Abie_las     |

:::

##### youngAge, missingLCCgroup and treed wetland

Pixels disturbed within `P(sim)$cutoffForYoungAge` years (default 15) are `youngAge`, a fuel class of its own.
Time since disturbance comes from the stand age maps and the fire polygons (`firePolysForAge`), per data year.
Non-forest pixels can also be `youngAge`, unless `P(sim)$nonForestCanBeYoungAge` is `FALSE`.

`sim$nonForestedLCCGroups` takes precedence over `P(sim)$forestedLCC`: a land cover class listed in a non-forest group is a categorical fuel even if it is also in `forestedLCC`.
This lets treed wetland, for example, be simulated as forest by LandR but be a land cover fuel in `fireSense`.
A flammable class in neither gets no fuel covariate.

Pixels with forested land cover but no cohorts (usually because there was no species data) have no biomass, so they are assigned to one of the non-forest groups, `sim$missingLCCgroup`.
It is estimated along with the fuel classes; otherwise it defaults to the first group.

### Usage

The module is normally run with `canClimateData` (for `historicalClimateRasters` and `climateVariables`) ahead of the three fit modules.
`fireSense_spreadFit` preparation needs the ignition preparation, so keep `fireSense_ignitionFit` in `P(sim)$whichModulesToPrepare`. Preparing `fireSense_ignitionFit` also prepares the escape data (`prepEscapeFitData`); the module `fireSense_EscapeFit` no longer exists and is rejected.


``` r
out <- SpaDES.project::setupProject(
  paths = list(projectPath = "~/fireSenseFit"),
  modules = c("PredictiveEcology/canClimateData@development", # needs its own parameters
              "PredictiveEcology/fireSense_dataPrepFit@development"),
  times = list(start = 2020, end = 2020),
  studyArea = mySA, # buffered to limit edge effects
  params = list(fireSense_dataPrepFit = list(
    .useCache = c(".inputObjects", "dataPrepBuild", "prepIgnitionFitData",
                  "prepEscapeFitData", "prepSpreadFitData")))
)
sim <- do.call(SpaDES.core::simInitAndSpades, out)
```

### Module inputs and parameters

Table \@ref(tab:moduleInputs-fireSense-dataPrepFit) shows the full list of module inputs.

<table class="table" style="margin-left: auto; margin-right: auto;">
<caption>(\#tab:moduleInputs-fireSense-dataPrepFit)(\#tab:moduleInputs-fireSense-dataPrepFit)List of (ref:fireSense_dataPrepFit) input objects and their description.</caption>
 <thead>
  <tr>
   <th style="text-align:left;"> objectName </th>
   <th style="text-align:left;"> objectClass </th>
   <th style="text-align:left;"> desc </th>
   <th style="text-align:left;"> sourceURL </th>
  </tr>
 </thead>
<tbody>
  <tr>
   <td style="text-align:left;"> climateVariables </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> Climate variable definitions for `climateData::prepClimateLayers` (canClimateData). Unless supplied, `.inputObjects` builds them from `climateVariablesForFire`. Declared as an input because `.inputObjects` sets it: a cached `.inputObjects` restores only declared inputs, so without this a cache hit returned no `climateVariables` and canClimateData failed. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> climateVariablesForFire </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> List with elements `ignition` and `spread`, each a character vector of climate variable names, with or without underscores (e.g., `CMD_sm` or `CMDsm`). IgnitionFit uses all of `ignition`; SpreadFit uses `spread`. Default: `ignition = c('CMD', 'cumMDC', 'CMD_sm', 'CMD_sp')`, `spread = 'auto'`: the `spreadClimateCandidates` variable that best separates the study area's worst fire years (see `spreadClimateSelection`). Unless supplied, `climateVariables` is built from these. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> cohortDatas </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> List of `cohortData` data.tables, one per `dataYears`, named `year&lt;year&gt;`. If not supplied, built by running Biomass_borealDataPrep for each data year. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> spreadFirePoints </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> List of spatial points, one per fire year, named `year&lt;year&gt;`; each point is the ignition location of one fire in `firePolys`. The default is the polygon centroids. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> spreadFitAdditionalColNames </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> Names of the ledger (`spreadFitPreRun`) columns to read. The default is `fireSenseUtils::spreadFitAdditionalColNamesTxt`. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> firePolys </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> List of fire polygons, one per year in `fireYears`, named `year&lt;year&gt;`. The default is the latest NBAC release. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> firePolysForAge </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> List of annual fire polygons used for time since disturbance; as `firePolys`, but starting `cutoffForYoungAge` years before the first of `fireYears`. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> disturbancePixelsByYear </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> List named by year of the pixels (of `rasterToMatch`) with a stand-replacing fire or harvest that year, from `LandR::prepInputsDisturbanceYear(byYear = TRUE)`. Made when Biomass_borealDataPrep's `ageDisturbanceSources` is `"all"`; then it replaces `firePolysForAge` and `historicalFireRaster` for time since disturbance (`youngAge`), so `youngAge` follows the same disturbances as the stand ages. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> historicalFireRaster </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> Optional raster of fire year, 1985-2020. If supplied it replaces `firePolysForAge` for time since disturbance. Only downloaded when `useRasterizedFireForSpread = TRUE`. </td>
   <td style="text-align:left;"> https://opendata.nfis.org/downloads/forest_change/CA_Forest_Fire_1985-2020.zip </td>
  </tr>
  <tr>
   <td style="text-align:left;"> historicalClimateRasters </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> List of SpatRasters of historical climate, named by climate variable, with layers named `year&lt;year&gt;`. Must be supplied, and must cover `fireYears`. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> ignitionFirePoints </td>
   <td style="text-align:left;"> SpatVector </td>
   <td style="text-align:left;"> Points of annual ignitions, of every fire size, with columns `YEAR` and `SIZE_HA`. The default is the fires of the current NFDB release with the `fireCauses` causes, without rows that repeat another row's date and location (`dropRepeatedFirePoints()`). </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> missingLCCgroup </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> The `nonForestedLCCGroups` name given to forested pixels that are absent from `cohortData`. The default is the first name; it is replaced if fuel classes are estimated. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> nonForestedLCCGroups </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> Named list of non-forest land cover classes, e.g. `list(wetland = c(19, 23, 32))`. Each group becomes a fuel covariate. The default is one group, `nf`, of every class that is neither forested nor non-flammable; it is replaced if fuel classes are estimated. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> pixelGroupMaps </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> List of `pixelGroupMap` SpatRasters matching `cohortDatas`, named `year&lt;year&gt;`. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> propFlammables </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> List of SpatRasters of the proportion of flammable land cover in a pixel, one per `dataYears`. Built with `rstLCCs` when that is not supplied. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> rasterToMatch </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> Template raster for `studyArea`. The default is 240 m, from SCANFI land cover. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> rasterToMatchLarge </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> Optional larger template. If supplied it defines `studyArea_biomassParam`; if not, `.inputObjects` sets it to `rasterToMatch` for Biomass_speciesData. Declared as an input because `.inputObjects` sets it (a cached `.inputObjects` restores only declared inputs). </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> rasterToMatchLargeELF </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> Optional. `fireSense_ELFs`' raster of the ELF's core (value `fireSenseUtils::fireSenseELFCoreValue`, 2) and buffer (1). The spread fit is fitted to the fires that start in the core, and the ignition and escape models to the core's ignitions; the buffer only removes edge effects. Without it every fire and ignition is in the core. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> rasterToMatch_biomassParam </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> Template raster for `studyArea_biomassParam`, passed to Biomass_borealDataPrep. Expected to cover at least `rasterToMatch` (formerly `rasterToMatchLarge`). </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> rstLCCs </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> List of land cover SpatRasters, one per `dataYears`, named `year&lt;year&gt;`, on `rasterToMatch_biomassParam`. The default is from `fireSenseUtils::makeFireSenseLCC`. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .ELFind </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> The ELF this run is for (`fireSenseUtils::polygonIDTxt` in the SpreadFit ledger), set by `fireSense_ELFs`; its row's species colours win when ledger rows disagree. Optional. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> sppEquiv </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> Table of LandR species equivalencies. The default is from `LandR::speciesInStudyArea`. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> standAgeMaps </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> List of stand age SpatRasters, one per `dataYears`, named `year&lt;year&gt;`; used to create `cohortDatas` and time since disturbance. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> spreadFirePolys </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> Not needed from the user: `firePolys` in the CRS of `rasterToMatch`, declared as an input because a later event modifies it. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> studyArea </td>
   <td style="text-align:left;"> SpatVector </td>
   <td style="text-align:left;"> Study area for all data. Should be buffered to limit edge effects on fire spread. </td>
   <td style="text-align:left;"> NA </td>
  </tr>
  <tr>
   <td style="text-align:left;"> studyArea_biomassParam </td>
   <td style="text-align:left;"> SpatVector </td>
   <td style="text-align:left;"> study area passed to Biomass_borealDataPrep for vegetation calibration </td>
   <td style="text-align:left;"> NA </td>
  </tr>
</tbody>
</table>

Parameters are in Table \@ref(tab:moduleParams-fireSense-dataPrepFit).

<table class="table" style="margin-left: auto; margin-right: auto;">
<caption>(\#tab:moduleParams-fireSense-dataPrepFit)(\#tab:moduleParams-fireSense-dataPrepFit)List of (ref:fireSense-dataPrepFit) parameters and their description.</caption>
 <thead>
  <tr>
   <th style="text-align:left;"> paramName </th>
   <th style="text-align:left;"> paramClass </th>
   <th style="text-align:left;"> default </th>
   <th style="text-align:left;"> min </th>
   <th style="text-align:left;"> max </th>
   <th style="text-align:left;"> paramDesc </th>
   <th style="text-align:left;"> cacheKey </th>
  </tr>
 </thead>
<tbody>
  <tr>
   <td style="text-align:left;"> areaMultiplier </td>
   <td style="text-align:left;"> numeric,.... </td>
   <td style="text-align:left;"> function.... </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Size of the unburned buffer sampled around each fire: a scalar (buffer area is `areaMultiplier fireSize`) or a quoted function of `fireSize`. The default is `function(size) 10 fireSenseUtils::multiplier(size)`, 10 times `fireSenseUtils::multiplier`; smaller multipliers gave wrong fits. See `?fireSenseUtils::bufferToArea`. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> bufferForFireRaster </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 1000 </td>
   <td style="text-align:left;"> 0 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Buffer distance within which separate patches of burned pixels count as one fire. Only used when `useRasterizedFireForSpread = TRUE`. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> ageDisturbanceSources </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> NFDB </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Which records reset stand age and `youngAge` at the last stand-replacing disturbance. `"NFDB"` (default): as before (NFDB fire polygons for the per-year stand ages; `firePolysForAge` or `historicalFireRaster` for `youngAge`). `"all"` (opt in): every record `LandR::prepInputsDisturbanceYear()` uses (NFDB, NBAC, CanLaD, NTEMS and Pre-CanLaD fire and harvest), or record names (any of `"NFDB"`, `"NBAC"`, `"CanLaD"`, `"NTEMS"`, `"PreCanLaD"`; a lone `"NFDB"` is the default), for the per-year `standAgeMaps` and a new `disturbancePixelsByYear`. Same parameter as in Biomass_borealDataPrep, which must match when both are in the simulation (`SpaDES.core::paramCheckOtherMods()`); set it in `.globals` to set both. Its own parameter, so a hindcast without Biomass_borealDataPrep builds `youngAge` as the fit did. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> cutoffForYoungAge </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 15 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Age at and below which pixels are considered 'young' (`young &lt;- age &lt;= cutoffForYoungAge`) </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> dataYears </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;"> 1985, 19.... </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Two or more increasing years for which vegetation, land cover and stand age are built (`cohortDatas`, `rstLCCs`, `standAgeMaps`, ...). Each fire year uses the latest data year strictly before it (a year's satellite vegetation already shows part of that year's fires), so every `fireYears` must be after the first, and every data year needs at least one fire year before the next data year. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> estimateFuelClasses </td>
   <td style="text-align:left;"> logical </td>
   <td style="text-align:left;"> TRUE </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Estimate fuel classes with `fireSenseUtils::assessFuelClasses`? Skipped if the user supplies `nonForestedLCCGroups`, `fuelClassTable` or a `FuelClass` column that differs from LandR's, or if a previous SpreadFit exists for the study area. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fireYears </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;"> 1986, 19.... </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Years of fire records to use for fitting. All must be after the first of `dataYears`, and `historicalClimateRasters` must cover all of them. The default runs from 1986, the year after the first SCANFI V2 year, to the latest year with historical climate for every tile (`fireSenseUtils::defaultFireYears()`); climate is the last of the inputs to reach a year. `fireSense_ELFs` takes its `fireYears` default from the same function. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> flammabilityThreshold </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 0.1 </td>
   <td style="text-align:left;"> 0 </td>
   <td style="text-align:left;"> 1 </td>
   <td style="text-align:left;"> Minimum proportion of flammable fine-resolution land cover for a `rasterToMatch` pixel to be flammable. Only used when `rstLCCs` is built here. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> forestedLCC </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 81, 210,.... </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Forested land cover classes - these differ from non-forest because the biomass and composition of fuels are taken into account by fireSense, while non-forest classes are treated categorically </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> igAggFactor </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 4 </td>
   <td style="text-align:left;"> 1 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Aggregation factor (number of `rasterToMatch` cells per side) for the ignition and escape covariates. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> escapeSizeHa </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 50 </td>
   <td style="text-align:left;"> 0 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Size (ha) of the whole fire polygon at and above which a fire escaped, and the smallest fire the spread model is fitted to. The escape model's response is the core ignitions that became a fire polygon of at least this size (`fireSenseUtils::escapeIgnitionPoints()`). Smaller fires' sizes become `nonEscapedFireSizesHa`. Checked against `escapeSizeHa` of the other modules (`SpaDES.core::paramCheckOtherMods()`), which must match. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fireCauses </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> natural,.... </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Cause groups of the fires all three models use: `"natural"`, `"unknown"`, `"human"`, `"other"` (`fireSenseUtils::fireCauseCodes()` maps them to NFDB `CAUSE` and NBAC `FIRECAUS` values; a missing cause is `"unknown"`). Sets the ignition points, the polygons that add an ignition and an escape, and the polygons the spread model is fitted to. Checked against `fireCauses` of the other modules (`SpaDES.core::paramCheckOtherMods()`), which must match. The ledger rows record it, and `"latest"` uses only fits made with the run's. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fuelClassCol </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> FuelClass </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> the column in `sppEquiv` that defines unique fuel classes. A column named `FuelClass` exists in the `LandR::sppEquivalencies_CA` and will be used by default. To change the `FuelClass` classifications, add a column to that table, or to `sim$sppEquiv` and then modify this `fuelClassCol` parameter </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fuelCovariates </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> domSecWe.... </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> How the spread-fit fuel covariates are represented. `"domSecWetland"` (default): `dom_agb_&lt;class&gt;` and `sec_agb_&lt;class&gt;` (the two fuel classes with the most total treed AGB over the fit study area) and `treedWetland_agb` (all tree AGB on treed-wetland pixels, removed from dom/sec there); other classes are not covariates; see `fireSenseUtils::fireSenseCovariatesCreate()`. `"species"`: the previous one column per fuel class. `fireSense_dataPrepPredict` follows whichever a fit used; this is not a parameter there. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> minBufferSize </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 5000 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Minimum number of cells in each fire's burned-plus-buffer sample, applied after `areaMultiplier`. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> minBurnableFireSizeHa </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> 0 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> A fire's spread-fit target size is its burned area on burnable pixels (`landcoverDTs`), the only pixels the fit can burn, not its polygon area. A fire with less than this (ha) on burnable pixels is left out of the spread fit (`fireBufferedListDT`); it stays in the escape data. `NA` (default) is `escapeSizeHa`: the spread objective scores only fires of at least `escapeSizeHa` (`fireSenseUtils::escapeSizePixels()`), so smaller ones would only add unscored buffers. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> minCovariateProp </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 0.05 </td>
   <td style="text-align:left;"> 0 </td>
   <td style="text-align:left;"> 1 </td>
   <td style="text-align:left;"> A land-cover class covering less than this proportion of the ELF's flammable pixels (most recent data year) is too rare to estimate a spread coefficient for. A non-forest class joins the non-forest group nearest its burn rate instead of being clustered on its own (`fireSenseUtils::assessFuelClasses()`); with less treed wetland than this there is no `treedWetland_agb` and its tree AGB stays in `dom_agb_ `/`sec_agb_ ` (`fireSenseUtils::fireSenseCovariatesCreate()`). `0` keeps every class. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> nonflammableLCC </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 0, 20, 3.... </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Non-flammable classes in `rstLCCs`; the default, `fireSenseUtils::fireSenseNonflammableLCC`, is no data, water, rock, snow/ice and barren land. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> nonForestCanBeYoungAge </td>
   <td style="text-align:left;"> logical </td>
   <td style="text-align:left;"> TRUE </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> if TRUE, burned non-forest will be treated as `youngAge`. Recommended to be TRUE as burned forest is often classified as non-forest. `youngAge` is resolved for each fire year from the data year's time since disturbance, which covers forest and non-forest alike, so `FALSE` is not supported and stops the spread and ignition preparation. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> scanfiVersion </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> V3 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> SCANFI land-cover version for non-forest land cover, `"V2"` or `"V3"`. Passed to `fireSenseUtils::makeFireSenseLCC()`. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> seedVegInit </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 1 </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Seed for the random draws of the nested `Biomass_borealDataPrep` runs that rebuild `cohortDatas` and `pixelGroupMaps` (the age and biomass models fit to a random subset of at most 50 rows per ecoregion x species; the choice of replacement land cover). It is the nested module's `.seed` for its `init` event, so the same seed gives the same vegetation on every machine, and it is part of that event's cache key. `NA`: no seed, as before (each run draws afresh; a cache hit replays its first draw). Change it to see how much the in-filling of missing data moves the results. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> sppEquivCol </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> LandR </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> column name in `sppEquiv` object that defines unique species in `cohortData` </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> heldOutFold </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA (default): unchanged. `1` or `2`: a cross-validation fold is being fitted (the same parameter as in `fireSense_spreadFit`), so the SpreadFit ledger is not relevant and `Init()` does not read it: `sim$spreadFitPreRun` stays NULL and this module derives the species, fuel and climate objects itself, as for an unfitted study area. Set it for every fireSense module at once with `.globals = list(heldOutFold = 1L)`; `Init()` stops if `fireSense_spreadFit` has a different value. Any other value is an error. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> doFit </td>
   <td style="text-align:left;"> logical </td>
   <td style="text-align:left;"> FALSE </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> The same parameter as in `fireSense_spreadFit`: FALSE (default) never fits, and `Init()` stops, before any data preparation, when the SpreadFit ledger (`spreadFitFilename`, or the newest production fits when that file is missing or empty) has no fit for this ELF; NA fits only an ELF without a ledger fit; TRUE always refits. When this ELF's ledger fit is reused (FALSE, or NA with a ledger row), the spread formula takes that fit's climate variable(s); when it is fitted, `climateVariablesForFire$spread` as given (`"auto"`: chosen afresh). Set it for every fireSense module at once with `.globals = list(doFit = ...)`. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> skipUnusedFitPrep </td>
   <td style="text-align:left;"> logical </td>
   <td style="text-align:left;"> TRUE </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> TRUE (default): a job that cannot fit, validate, profile or hold out a fold (`fireSenseUtils::fitDataNeeded()`: `doFit` FALSE, no `heldOutFold`, `fireSense_spreadFit`'s `mode` without "validate" or "profile") leaves out the spread covariates, the slowest step and the one only a fit reads, and makes only the spread fire data (`prepSpreadFitFireData`: the fire polygons, `escapeFireSet`) that the ignition and escape data need. The ignition and escape prep (`prepIgnitionFitData`, `prepEscapeFitData`) follows `fireSense_ignitionFit`'s own `doFit`: left out when it is FALSE (the ledger's fits are used), and then so is `prepSpreadFitFireData`; run when it is TRUE or NA. `ignitionFirePoints` and `nonEscapedFireSizesHa` are still made, from the input points. FALSE: prepare everything, as before this parameter existed. The same parameter of `fireSense_spreadFit`: set it for both with `.globals = list(skipUnusedFitPrep = FALSE)`; init stops if they differ on it or on `doFit` (`fireSense_ignitionFit`'s `doFit` may differ: refit one model, read the other's ledger fit). Not part of the cache keys. </td>
   <td style="text-align:left;"> FALSE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> saveFitTables </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Which fit tables to write to `outputPath(sim)` as qs2 files, `"ignition"` (`fireSense_ignitionCovariates`) and/or `"escape"` (`fireSense_escapeCovariates`); default none. Each file is the exact table the fit is trained on (every covariate, `pixelID`, `year`, the response), named for the table and the run's ELF (`sim$.ELFind`), and listed in `outputs(sim)`. They are written by their own, never cached event after the prep events, so a cached `prepIgnitionFitData` still writes them. Changes no table. Not part of the cache keys. </td>
   <td style="text-align:left;"> FALSE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> spreadClimateCandidates </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> CMD, cum.... </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> The climate variables `climateVariablesForFire$spread = "auto"` chooses among (ClimateNA names, with or without underscores). Not the ignition variables: those are `climateVariablesForFire$ignition`, which IgnitionFit uses whole. Their layers are prepared with the others (`.inputObjects`), but only the chosen one enters the spread tables. Ignored unless `spread` is "auto". Each must increase with dryness, except precipitation (`PPT `), which decreases. Changing it re-runs the cached events, like any other parameter. Default: the default ignition variables, summer maximum temperature (`Tmax_sm`) and summer precipitation (`PPT_sm`). </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> spreadFitGoogleDriveFolder </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> https://.... </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> URL of the Google Drive folder holding the ledger of previous SpreadFit results (`spreadFitFilename`), read with `reproducible::CacheGeo`. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> spreadFitFilename </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> latest </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Name of the ledger file in `spreadFitGoogleDriveFolder`: study area polygons with their fitted SpreadFit parameters. `"latest"` (the default) takes each polygon's newest fit this run can use, from any ledger file (`fireSenseUtils::latestSpreadFits()`); a name (e.g. an experiment's) reads that file only. With `doFit` FALSE, a file that is missing or has no rows reads "latest" from the production folder, so a run that only reads a fit needs no ledger of its own. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> spreadCovariates </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> all </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> `"all"` (the default): the spread formula has the covariates (climate, `youngAge`, fuel, non-forest). `"none"`: the null model, the formula `~ 1` (an intercept and no covariate), the baseline that a spread fit with covariates has to beat. `"climate"`: the intercept and the spread climate variable(s) only. `"fuel"`: the intercept and everything else `"all"` has: `youngAge`, fuel biomass classes and non-forest classes (vegetation state goes with fuel). With `"none"`, `"climate"` and `"fuel"` (arms of an ANOVA of spread-fit quality) the covariate tables are still made, so everything downstream finds its inputs. `"fuel"` has no climate covariate: `fireSense_spreadFit` stops with `spreadLink = "climateOutside"` or `spreadClimate = "activation"`. Needs `spreadIntercept = TRUE`. Ignored if `sim$fireSense_spreadFormula` is supplied. A hindcast of a null fit sets it too (`.globals`). </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> spreadInteractions </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Interaction terms of the spread formula. `character(0)` (the default): none, and the formula string is byte-identical to what it was. `"climate:fuel"`: one term for each spread climate variable and each fuel covariate (`fireSenseUtils::spreadFuelCols()`), e.g. `CMD:dom_agb_Pice_mar`, after the main effects; `fireSense_spreadFit` fits each with its own coefficient (bounded symmetrically, no sign constraint). Each is the product of the two covariates after each is rescaled to 0-1 and centred (0 where `youngAge` cleared the fuel), so each main effect is the slope at the mean of the other covariate, (`fireSenseUtils::spreadProbFromIntegerCovs()`), in the fit and in `fireSense_spreadPredict`. With `spreadClimateSplit` the climate part is the between-year term: `CMD_yr:fuel`, never `CMD_dev`. Needs climate and fuel covariates (`spreadCovariates = "all"`). Ignored if `sim$fireSense_spreadFormula` is supplied. Needs a `fireSense_spreadFit` and a `fireSense_spreadPredict` that know interactions. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> spreadIntercept </td>
   <td style="text-align:left;"> logical </td>
   <td style="text-align:left;"> TRUE </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> If `TRUE`, the spread formula has an intercept (`~ 1 + ...`) and `fireSense_spreadFit` fits it, with the covariates centred, so the coefficients describe variation and the intercept the level. Covariates are rescaled to 0-1 and so are all &gt;= 0: without an intercept the level of the linear predictor is set by the coefficients alone, and a climate coefficient trades off against the fuel and non-forest ones (ELF 13.1). `TRUE` is the default; `FALSE` gives `~ 0 + ...`. Ignored if `sim$fireSense_spreadFormula` is supplied. Needs a `fireSense_spreadFit` and a `fireSense_spreadPredict` that know the intercept. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> spreadClimateSplit </td>
   <td style="text-align:left;"> logical </td>
   <td style="text-align:left;"> FALSE </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> `FALSE` (the default): the spread formula has one term for the climate variable, `C`, as always (the formula string is unchanged). `TRUE`: it has two, each with its own coefficient: `&lt;C&gt;_yr`, the year's median of `C` over the ELF's burnable pixels (the same value for every pixel of a year: the year-to-year swings), and `&lt;C&gt;_dev`, `C` minus that median (a pixel's departure from its year's median: the spatial gradient within a year). One coefficient for both let the gradient, which is confounded with fuel, set the year-to-year slope. The median is taken over the ELF's burnable pixels, not the fire buffers, so `fireSense_spreadPredict` computes the same value from a year's climate layer (`fireSenseUtils::splitSpreadClimate()`). `CMD ` and `MDC ` terms are bounded below by 0, as before; others are not. Ignored if `sim$fireSense_spreadFormula` is supplied. A prediction needs no setting: `fireSense_spreadPredict` reads the terms from the ledger row. A ledger fit that is reused (`doFit` FALSE) keeps its own split, whatever this says. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> spreadClimateCurve </td>
   <td style="text-align:left;"> logical </td>
   <td style="text-align:left;"> FALSE </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> `FALSE` (the default): the spread formula is unchanged. `TRUE`: it has an extra term for each spread climate variable `C`, `&lt;C&gt;_curve = softplus(C - k, s)` (`fireSenseUtils::softplus()`: smooth, no corner), with its own coefficient, so the climate response can steepen above `k` when the coefficient is positive; a negative one flattens the dry side (the sign is free). `k` and `s` are the median and sd of `C` can steepen (or flatten) above `k` (dry years); `C` keeps its own term. `k` is the ELF's median of `C` over the burnable pixels in all the fit's years, one number for the ELF. It is stored in the ledger row (`fireSenseUtils::spreadFitClimateCurveParsTxt`), and `fireSense_spreadPredict` builds the term from it (`fireSenseUtils::addClimateCurve()`). With `spreadClimateSplit` the curve is of `C`, the pixel's value, beside the `_yr` and `_dev` terms. Ignored if `sim$fireSense_spreadFormula` is supplied. A prediction needs no setting: it reads `k` and `s` from the ledger row. A ledger fit that is reused (`doFit` FALSE) keeps its own curve terms and their `k` and `s`, whatever this says. Needs a `fireSense_spreadFit` that writes them. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> targetFuelClasses </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> 5 </td>
   <td style="text-align:left;"> 1 </td>
   <td style="text-align:left;"> 7 </td>
   <td style="text-align:left;"> the target number of unique fuel classes when using semi-automated approach </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> useRasterizedFireForSpread </td>
   <td style="text-align:left;"> logical </td>
   <td style="text-align:left;"> FALSE </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Use `historicalFireRaster` in place of fire polygons for spread? Not currently supported: `TRUE` stops with an error when preparing SpreadFit. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> wholeLandscapeSpreadCovariates </td>
   <td style="text-align:left;"> logical </td>
   <td style="text-align:left;"> FALSE </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> If `TRUE`, `fireSense_annualSpreadFitCovariates` and `fireSense_nonAnnualSpreadFitCovariates` have every flammable pixel of the study area, not only the fire buffers (same names and columns), so that `fireSense_spreadFit` can re-simulate fires cut at a buffer edge at their true size. The buffer tables are then not made. `fireBufferedListDT` and the fire objects are unchanged. Costs minutes and 0.5-1.5 GB per ELF in the event cache. The parameter is in the `prepSpreadFitData` cache key, so that event runs once more after this module version even when it is `FALSE`. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> whichModulesToPrepare </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> fireSens.... </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Which fireSense fit modules to prep? defaults to both. Preparing `fireSense_ignitionFit` prepares its ignition and escape data. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .plots </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> screen </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Passed to `types` in `Plots()`, e.g. "screen" (default), "png": the historical fire maps of the fit data. `NA` or `NULL`: no plots. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .studyAreaName </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;">  </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> `studyArea` name used in file names and cache tags; `NULL` derives it from `sim$studyArea`. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .useCache </td>
   <td style="text-align:left;"> logical </td>
   <td style="text-align:left;"> FALSE </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Should this entire module be run with caching activated? This is intended for data-type modules, where stochasticity and time are not relevant </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .neverCache </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> init, sa.... </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Events that are never cached, whatever `.useCache` says (read by SpaDES.core, 3.2.1.9037 or later): `saveFitTables` writes files, which a cache hit would skip. `init` asks Google Drive whether the spread-fit ledger already has parameters for this study area, and a cached `init` replays an older answer. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
  <tr>
   <td style="text-align:left;"> .useCacheArgs </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> list(.ca.... </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> NA </td>
   <td style="text-align:left;"> Extra `reproducible::Cache()` arguments, by event. A cached event's digest covers this module's code but not the package functions it calls, so `dataPrepBuild` and `prepSpreadFitData` pass those in `.cacheExtra`: a changed function then re-runs the event. Every cached event after `init` also keys on `sim$spreadFitPreRun`, evaluated when the event runs: `Init()` has by then assigned it (this study area's ledger rows, or `NULL`), so a new fit of this study area re-runs the events, while rows of other study areas do not. </td>
   <td style="text-align:left;"> TRUE </td>
  </tr>
</tbody>
</table>

### Events

All events run once, at `start(sim)`.

##### init

Checks Google Drive for a previous SpreadFit (see above). It cannot be cached, because that would freeze the answer.

##### dataPrepBuild

Runs straight after `init`, before other modules' `init`.
Puts `rstLCCs` on `rasterToMatch`, and builds, per data year, `flammableRTMs`, `landcoverDTs` and `nonForest_timeSinceDisturbances`.
Fuel classes are estimated here.
Can be cached: add `"dataPrepBuild"` to `.useCache`.

##### prepIgnitionFitData

Fuel, climate and lightning rasters are aggregated by `P(sim)$igAggFactor`, and ignitions are counted per coarse pixel and year.
`sim$fireSense_ignitionCovariates` has one row per coarse pixel and year.
Fitted probabilities only apply at that resolution, so the template `sim$ignitionFitRTM` is also output, with attributes `nonNAs` (the number of rows) and `meanForestB`.
No ignition formula is built: fireSense_ignitionFit fits with xgboost, which does not use one.

##### prepEscapeFitData

Adds an `escapes` column to the ignition covariates: the ignitions that grew beyond one `rasterToMatch` pixel (not one coarse pixel).
Builds `sim$fireSense_escapeFormula` if it was not supplied. Needs `prepIgnitionFitData`.

##### prepSpreadFitData

Spread uses fires of every cause, where ignition uses lightning- and natural-caused ones only, and only fires larger than one pixel.
Each fire needs an ignition point in a flammable pixel inside its polygon (`sim$spreadFirePoints`; default the polygon centroid); `fireSenseUtils::harmonizeFireData()` enforces this.
Each fire polygon is buffered, with the buffer size set by `P(sim)$areaMultiplier` and `P(sim)$minBufferSize`, and only burned and buffer pixels are kept (`sim$fireBufferedListDT`).
The module stops if buffer pixels are fewer than five times the burned pixels.

To keep the objects small for the optimizer, the covariates are split in two:
`sim$fireSense_annualSpreadFitCovariates`, one table of climate per fire year, and `sim$fireSense_nonAnnualSpreadFitCovariates`, one table of fuels per data year.
Fuel columns that are all zero are dropped.
Builds `sim$fireSense_spreadFormula` if it was not supplied.
`P(sim)$useRasterizedFireForSpread = TRUE` is not currently supported.

##### plotAndMessage, cleanUp

`plotAndMessage` is a placeholder; `cleanUp` frees memory.

### Module outputs

Description of the module outputs (Table \@ref(tab:moduleOutputs-fireSense-dataPrepFit)).

<table class="table" style="margin-left: auto; margin-right: auto;">
<caption>(\#tab:moduleOutputs-fireSense-dataPrepFit)(\#tab:moduleOutputs-fireSense-dataPrepFit)List of (ref:fireSense-dataPrepFit) outputs and their description.</caption>
 <thead>
  <tr>
   <th style="text-align:left;"> objectName </th>
   <th style="text-align:left;"> objectClass </th>
   <th style="text-align:left;"> desc </th>
   <th style="text-align:left;"> events </th>
  </tr>
 </thead>
<tbody>
  <tr>
   <td style="text-align:left;"> climateVariablesForFire </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> As the input. If previous SpreadFits exist, `spread` becomes the climate variables of all of them (prediction blends neighbour ELFs) plus this ELF's own, and they are added to `ignition`. The spread formula has only this ELF's own (see `doFit`). </td>
   <td style="text-align:left;"> .inputOb.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> spreadFitPreRun </td>
   <td style="text-align:left;"> data.frame </td>
   <td style="text-align:left;"> Ledger rows of previous SpreadFit results that overlap `studyArea`, from `CacheGeo`: a geometry column (convert with `sf::st_as_sf`), plus `polygonID` and the columns in `spreadFitAdditionalColNames`. `NULL` if there is no previous fit. `Init()` always assigns it (`fireSense_ELFs` may have put the whole ledger there before). It is not an input: as one, it would be in the `.inputObjects` cache key and any ELF's new fit would redo the data preparation. The cached events after `init` key on it through `.useCacheArgs`, so a cached event cannot restore an old row over the one `Init()` just read. </td>
   <td style="text-align:left;"> init </td>
  </tr>
  <tr>
   <td style="text-align:left;"> studyAreaWithSpreadParams </td>
   <td style="text-align:left;"> sf </td>
   <td style="text-align:left;"> Same as `spreadFitPreRun`; not created if there is no previous fit. </td>
   <td style="text-align:left;"> init </td>
  </tr>
  <tr>
   <td style="text-align:left;"> sppColorVect </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> Named vector of hex colours, one per species. Only created if a previous SpreadFit exists, from the `sppEquiv` stored with it. </td>
   <td style="text-align:left;"> init </td>
  </tr>
  <tr>
   <td style="text-align:left;"> sppNameVector </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> Sorted species names (`sppEquivCol`) from the `sppEquiv` stored with a previous SpreadFit; only created if one exists. </td>
   <td style="text-align:left;"> init </td>
  </tr>
  <tr>
   <td style="text-align:left;"> spreadClimateSelection </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> With `climateVariablesForFire$spread = 'auto'`: each candidate's AUC for separating the worst quarter of fire years (by area burned), its Spearman correlation, and which was chosen. </td>
   <td style="text-align:left;"> prepSpre.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> climateVariables </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> Climate variable definitions, as used by `climateData::prepClimateLayers` (canClimateData). Unless supplied, built from `climateVariablesForFire` (and, when `spread` is "auto", `spreadClimateCandidates`) for `fireYears` (and canClimateData's `projectedClimateYears`, if any). If a previous SpreadFit exists, the variables of that fit are added. </td>
   <td style="text-align:left;"> .inputOb.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fireBufferedListDT </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> list of data.tables with fire id, `pixelID`, and buffer status, of the fires the spread model is fitted to: those that start in the core with at least `minBurnableFireSizeHa` on burnable pixels. </td>
   <td style="text-align:left;"> prepSpre.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fuelClassTable </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> Fuel class assigned to each tree species; only created if fuel classes are estimated. </td>
   <td style="text-align:left;"> dataPrep.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> spreadFirePolys </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> List of annual fire polygons of the escaped fires, core and buffer start, matched to their harmonized start points (`escapeFireSet`); `spreadFirePoints` and `fireBufferedListDT` have the core-start fires only. </td>
   <td style="text-align:left;"> dataPrep.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fireSense_annualSpreadFitCovariates </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> List of data.tables, one per fire year, of `pixelID` and the spread climate covariates in the fire buffers (every flammable pixel with `wholeLandscapeSpreadCovariates`). </td>
   <td style="text-align:left;"> prepSpre.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> climateCurvePars </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> With `spreadClimateCurve`, `k` and `s` of each spread climate variable's curve term (`fireSenseUtils::climateCurvePars()`), which `fireSense_spreadFit` stores in the ledger row; `NULL` without curve terms. </td>
   <td style="text-align:left;"> prepSpre.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fireSense_escapeCovariates </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> ignition covariates with added column of escapes </td>
   <td style="text-align:left;"> prepEsca.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> nonEscapedFireSizesHa </td>
   <td style="text-align:left;"> numeric </td>
   <td style="text-align:left;"> Sizes (ha) of this study area's natural-cause fires (`ignitionFirePoints`) below `escapeSizeHa`, for giving a forecast's non-escaped ignitions a size. </td>
   <td style="text-align:left;"> init </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fireSense_escapeFormula </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> formula for escape, using fuel classes and landcover, as character </td>
   <td style="text-align:left;"> prepEsca.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fireSense_ignitionCovariates </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> table of aggregated ignition covariates with annual ignitions: one row per coarse pixel (`igAggFactor`) and year, with `pixelID`, `year`, `ignitions` (those that start in the core of `rasterToMatchLargeELF`), the covariates, and `coreFraction`, the share of the pixel's flammable cells that are in the core (1 inside the core, 0 in the buffer, fractional at the edge). `coreFraction` is an exposure, not a covariate: fireSense_ignitionFit weights the pixel by it. </td>
   <td style="text-align:left;"> prepIgni.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fireSense_nonAnnualSpreadFitCovariates </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> List of data.tables, one per `dataYears`, of `pixelID` and the fuel covariates in the fire buffers (every flammable pixel with `wholeLandscapeSpreadCovariates`). </td>
   <td style="text-align:left;"> prepSpre.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fireSense_spreadFormula </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> formula for spread, using climate and vegetation covariates, as character </td>
   <td style="text-align:left;"> prepSpre.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fuelClassRoles </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> Only when `fuelCovariates = "domSecWetland"`: `list(domClass =, secClass =)`, the fuel classes chosen once for this ELF by `fireSenseUtils::chooseDomSecFuelClasses()`. Both `NA` with `fuelCovariates = "species"` or when the ELF has no tree fuel class. </td>
   <td style="text-align:left;"> prepSpre.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> ignitionFirePoints </td>
   <td style="text-align:left;"> SpatVector </td>
   <td style="text-align:left;"> The input, in the CRS of `rasterToMatch` and clipped to `studyArea`; `prepIgnitionFitData` makes it the core's ignition points (`fireSenseUtils::escapeIgnitionPoints()`) with column `escaped`: the points of buffer-start fires are left out and each core-start escape polygon that no point matches adds one at its start. </td>
   <td style="text-align:left;"> .inputOb.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> ignitionFitRTM </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> Template raster with the resolution and extent of `fireSense_ignitionCovariates`. Attributes: `nonNAs`, the number of rows in that table, and `meanForestB`, the mean forest biomass per pixel. </td>
   <td style="text-align:left;"> prepIgni.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> landcoverDTs </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> List of data.tables, one per `dataYears`, of `pixelID` and a 0/1 column per non-forest group, for flammable pixels. </td>
   <td style="text-align:left;"> dataPrep.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> lightningMaps </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> A 4-layer SpatRaster of lightning: lightningDays, lightningDensity, positiveCG, lightningMaxDensity </td>
   <td style="text-align:left;"> prepIgni.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> missingLCCgroup </td>
   <td style="text-align:left;"> character </td>
   <td style="text-align:left;"> As the input, or the estimated group if fuel classes are estimated. </td>
   <td style="text-align:left;"> .inputOb.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> nonForestedLCCGroups </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> As the input, or the estimated groups if fuel classes are estimated. </td>
   <td style="text-align:left;"> .inputOb.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> nonForest_timeSinceDisturbances </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> List of SpatRasters, one per `dataYears`, of years since disturbance in flammable pixels, forested or not. </td>
   <td style="text-align:left;"> dataPrep.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> rstLCCs </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> The input, on `rasterToMatch`. </td>
   <td style="text-align:left;"> .inputOb.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> flammableRTMs </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> List of binary SpatRasters of flammable land cover on `rasterToMatch`, one per `dataYears`. </td>
   <td style="text-align:left;"> dataPrep.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> sppEquiv </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> sppEquiv table potentially modified with new or overwritten fuel class </td>
   <td style="text-align:left;"> .inputOb.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> spreadFirePoints </td>
   <td style="text-align:left;"> list </td>
   <td style="text-align:left;"> List of ignition points, one per fire year, for the fires larger than one pixel that start in the core, harmonized with `spreadFirePolys`. Column `fireSenseUtils::burnableHaTxt` is each fire's burned area (ha) on burnable pixels, the spread fit's target size. </td>
   <td style="text-align:left;"> .inputOb.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> escapeFireSet </td>
   <td style="text-align:left;"> SpatVector </td>
   <td style="text-align:left;"> The start of every escaped fire (`escapeSizeHa`, `fireCauses`), core and buffer, from `fireSenseUtils::escapeFireSet()` with `spreadFirePoints` as starts: `YEAR`, the fire ID, `polyHa`, `burnableHa`, `pixelID` and `core`. Only `core` fires are in `spreadFirePoints` and `fireBufferedListDT`; `spreadFirePolys` keeps all, so the ignition and escape data can leave out the NFDB points of buffer-start fires. </td>
   <td style="text-align:left;"> prepSpre.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> fireSense_spreadFitCorePixels </td>
   <td style="text-align:left;"> integer </td>
   <td style="text-align:left;"> `pixelID`s (cells of `rasterToMatch`) in the ELF's core, where `rasterToMatchLargeELF` is `fireSenseUtils::fireSenseELFCoreValue`; every pixel without `rasterToMatchLargeELF`. The spread fit scores area burned on these. </td>
   <td style="text-align:left;"> prepSpre.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> propFlammable </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> Last element of `propFlammables`. </td>
   <td style="text-align:left;"> dataPrep.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> standAgeMap </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> The element of `standAgeMaps` for Biomass_borealDataPrep's `dataYear` (see `vegStartYearName()`). </td>
   <td style="text-align:left;"> dataPrep.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> rstLCC_RTM </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> Last element of the output `rstLCCs`, i.e., on `rasterToMatch`. </td>
   <td style="text-align:left;"> dataPrep.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> rstLCC </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> The element of the input `rstLCCs` for Biomass_borealDataPrep's `dataYear` (see `vegStartYearName()`), on `rasterToMatch_biomassParam`. </td>
   <td style="text-align:left;"> dataPrep.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> flammableRTM </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> Last element of `flammableRTMs`. </td>
   <td style="text-align:left;"> dataPrep.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> landcoverDT </td>
   <td style="text-align:left;"> data.table </td>
   <td style="text-align:left;"> Last element of `landcoverDTs`. </td>
   <td style="text-align:left;"> dataPrep.... </td>
  </tr>
  <tr>
   <td style="text-align:left;"> nonForest_timeSinceDisturbance </td>
   <td style="text-align:left;"> SpatRaster </td>
   <td style="text-align:left;"> Last element of `nonForest_timeSinceDisturbances`. </td>
   <td style="text-align:left;"> dataPrep.... </td>
  </tr>
</tbody>
</table>

### Links to other modules

This module links to [fireSense_ignitionFit](https://github.com/PredictiveEcology/fireSense_ignitionFit) and [fireSense_spreadFit](https://github.com/PredictiveEcology/fireSense_spreadFit)

### Getting help

Contact the authors for help. 

<https://github.com/PredictiveEcology/fireSense_dataPrepFit/issues>

## References

<!-- autogenerated from bibligraphy -->
