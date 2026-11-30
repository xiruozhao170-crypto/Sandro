## Supplementary figures

This appendix contains three figures covering annual WPSH indices, regional rainfall relationships and uncertainty in future changes. The six MIROC6 and seven ACCESS-CM2 SST/rainfall figures in the main text are not repeated. Research figures are numbered continuously from 1 to 25.

![Figure 23 ACCESS annual WPSH indices](figure23)

**Figure 23. Streamfunction-based WPSH indices for six ACCESS-CM2 combinations.** Members r1, r2 and r5 under SSP245 and SSP585; historical period 1900–2014 and future period 2015–2100. The 850 hPa streamfunction EOF indices use their respective historical standardisation baselines, and values above 1.5 define strong events. Curves from harmonic and nearest-neighbour extension correlate above 0.99999 and identify the same event years.

Figure 23 complements the summary statistics in Figure 18 by showing interannual fluctuations, event timing and the historical-to-future transition. Future standard deviations and event-frequency point estimates are higher in all six combinations, but this does not imply a monotonic year-by-year increase; the intervals in Figure 25 provide additional context. The combinations partly share historical realisations and are not six independent models. Agreement between the two filling methods indicates little sensitivity to this preprocessing choice.

![Figure 24 WPSH regional rainfall associations](figure24)

**Figure 24. Conditional WPSH associations with rainfall in three land regions.** Partial correlations control for PDO and preceding-winter and contemporaneous ENSO. The geographical boxes were fixed before calculation and are not exact drainage basins; ocean cells are excluded. Lines show 95% intervals and filled points denote q<0.05 after common adjustment.

Yangtze correlations are positive in all nine historical or future ACCESS combinations (0.275–0.552), and all meet the common significance criterion. ERA5 gives the same direction, while contemporaneous NCEP is weaker. These regional statistics complement the WPSH, moisture and Yangtze rainfall interpretation in the main text. All datasets and three regions are retained. The nine combinations are not independent models, and the results neither imply agreement everywhere nor directly establish PDO causality.

![Figure 25 WPSH change intervals](figure25)

**Figure 25. Block-resampling intervals for future WPSH variability and event-frequency changes.** Historical 1900–2014 and future 2015–2100 are compared using the same historical baseline and strong-event threshold of 1.5. The no-change reference is 1 for standard-deviation ratios on the left and 0 for event-frequency differences on the right; the latter are in percentage points. Lines indicate 95% uncertainty intervals.

All six standard-deviation ratio point estimates exceed 1, but only the SSP585 r5 interval is entirely above 1 (1.068–1.492). Event-frequency difference intervals exceed zero for SSP245 r1 and SSP585 r1; the others include zero. Thus, Figure 25 supports increases in some combinations while showing that a common sign does not mean that every individual increase is clearly resolved.

@@APPENDIX_DATA@@

## Data and processing notes

### Observations and model data

SST is referenced to ERSSTv4 and land rainfall to GPCC Full Data Monthly v2018 at 0.5°. Historical comparisons use 1900–2014 and future simulations use 2015–2100. WPSH position uses NCEP/NCAR 500 hPa geopotential height; interannual WPSH variability uses ERA5 and NCEP/NCAR 850 hPa winds. Sources include ESGF, ERSST, GPCC, ERA5 and NOAA PSL. The initial MIROC6 work also used local copies supplied to the project.

MIROC6 includes historical r1–r10 and future r1, r5 and r9 under SSP126, SSP245, SSP370 and SSP585. ACCESS-CM2 SST and rainfall retain r1–r5 under SSP245 and SSP585; WPSH and related mechanism analysis uses r1, r2 and r5, while future spectra use r2, r3 and r5. The three-member selections follow visual comparison of historical rainfall with observations, using the north–central–south dry–wet–dry configuration, rather than a claim of optimal domain-wide correlations.

The initial MIROC6 single-member analysis corresponds to r10i1p1f1. Future results in this report were recalculated from original tos/pr for r1, r5 and r9. Observations are excluded from ensemble variance calculations. ACCESS-CM2 SSP245 r3 rainfall uses a complete replacement copy from NCI version v20200428.

### Processing and data matching

PDO is defined by EOF1 of detrended North Pacific monthly SST. A nine-year running mean of standardised PC1 is used for phase classification, while unsmoothed indices are used for spectra and annual mechanism analysis. Rainfall is calculated on the GPCC land grid, excluding ocean cells from statistics and shading. Positive-minus-negative composites and future-minus-historical changes in those composites are presented separately, both in mm/day.

The 500 hPa single-level subsets and full-level files come from the same underlying data. Equivalent-area thresholds compare relative WPSH contours across mean states; they neither add a uniform height correction nor demonstrate an increase in mean enclosed area. The 850 hPa data are additional global ua/va fields. Each ACCESS scenario concatenates 1900–2100 and uses 1900–2014 for standardisation. Shared historical segments are not treated as independent samples.

### Moisture and regional relationships

The primary observational window is 1979–2014, with NCEP 1948–2014 as the long-period comparison. Model indices are paired with SST and rainfall from the same member and scenario. Series are detrended and standardised, controlling for preceding-winter and summer ENSO. Moisture data from NOAA PSL include NCEP winds, specific humidity and surface pressure. Integration uses eight levels at 1000, 925, 850, 700, 600, 500, 400 and 300 hPa, excluding below-ground layers. Submonthly disturbances, evaporation and storage are not included.

Interval estimation accounts for consecutive years, and the common comparisons also account for multiple testing. Differences across datasets, members and periods are retained, particularly for the sensitive PDO–WPSH and WPSH–convergence links. Code, annual data, figures and full statistics are archived with the Sandro project; large raw data files are stored separately. Figure 22 redraws the proposal's PDO–EASM framework while distinguishing its hypotheses from the project results.
