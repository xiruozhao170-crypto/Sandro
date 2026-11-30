## Appendix: Data and processing notes

### Observations and model data

SST is referenced to ERSSTv4 and land rainfall to GPCC Full Data Monthly v2018 at 0.5°. Historical comparisons use 1900–2014 and future simulations use 2015–2100. WPSH position uses NCEP/NCAR 500 hPa geopotential height; interannual WPSH variability uses ERA5 and NCEP/NCAR 850 hPa winds. Sources include ESGF, ERSST, GPCC, ERA5 and NOAA PSL.

MIROC6 includes historical r1–r10 and future r1, r5 and r9 under SSP126, SSP245, SSP370 and SSP585. ACCESS-CM2 SST and rainfall retain r1–r5 under SSP245 and SSP585; future spectra, WPSH and related mechanism analysis consistently use r1, r2 and r5. The three-member selections follow visual comparison of historical rainfall with observations, using the north–central–south dry–wet–dry configuration, rather than a claim of optimal domain-wide correlations.

The initial MIROC6 single-member analysis corresponds to r10i1p1f1. Future results in this report were recalculated from original tos/pr for r1, r5 and r9. Observations are excluded from ensemble variance calculations. ACCESS-CM2 SSP245 r3 rainfall uses a complete replacement copy from NCI version v20200428.

### Processing and data matching

PDO is defined by EOF1 of detrended North Pacific monthly SST. A nine-year running mean of standardised PC1 is used for phase classification, while unsmoothed indices are used for spectra and annual mechanism analysis. Rainfall is calculated on the GPCC land grid, excluding ocean cells from statistics and shading. Positive-minus-negative composites and future-minus-historical changes in those composites are presented separately, both in mm/day.

The 500 hPa single-level subsets and full-level files come from the same underlying data. The 850 hPa data are additional global ua/va fields. Each ACCESS scenario concatenates 1900–2100 and uses 1900–2014 for standardisation. Shared historical segments are not treated as independent samples.

### Moisture and regional relationships

The primary observational window is 1979–2014, with NCEP 1948–2014 as the long-period comparison. Model indices are paired with SST and rainfall from the same member and scenario. Series are detrended and standardised, controlling for preceding-winter and summer ENSO. Moisture data from NOAA PSL include NCEP winds, specific humidity and surface pressure. Integration uses eight levels at 1000, 925, 850, 700, 600, 500, 400 and 300 hPa, excluding below-ground layers. Submonthly disturbances, evaporation and storage are not included.

Interval estimation accounts for consecutive years, and the common comparisons also account for multiple testing. Differences across datasets, members and periods are retained, particularly for the sensitive PDO–WPSH and WPSH–convergence links.
