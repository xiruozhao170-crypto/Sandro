## Abstract

This project examines whether the relationship between the Pacific Decadal Oscillation (PDO) and East Asian summer rainfall remains stable under future warming. We first analysed sea surface temperature (SST) empirical orthogonal functions (EOFs), PDO phases and rainfall composites using ERSSTv4, GPCC and MIROC6. After finding no consistent direction of future rainfall change across the MIROC6 members, we extended the analysis to ACCESS-CM2 and added spectral, subtropical-high and moisture diagnostics. The historical period is 1900–2014 and the future period is 2015–2100. MIROC6 includes ten historical members and three future members, r1, r5 and r9, under four SSP scenarios. The ACCESS-CM2 SST and rainfall analysis includes five members under SSP245 and SSP585.

The MIROC6 results show that similar PDO SST patterns can accompany substantially different rainfall patterns. In historical ACCESS-CM2 simulations, area-weighted spatial correlations of the PDO SST pattern with observations range from 0.205 to 0.844, whereas unweighted rainfall-composite correlations range from −0.228 to 0.204. Future rainfall also differs across members. Spectral analysis identifies different dominant time scales. In the circulation analysis, the future standard deviation of the western Pacific subtropical high (WPSH) index increases by 2.4%–27.3% in all six ACCESS-CM2 member–scenario combinations, and strong-event frequencies also increase, although the magnitude remains uncertain in several combinations.

The WPSH–Yangtze rainfall relationship is more consistent. After controlling for PDO and ENSO, partial correlations are positive in all three historical members and six future combinations of ACCESS-CM2 (0.275–0.552); the corresponding ERA5 value is 0.397. Positive relationships between the WPSH and northward moisture transport on its western flank, and between moisture convergence and Yangtze rainfall, provide a circulation-based explanation. The PDO–WPSH relationship remains dependent on the period and member, so the full pathway cannot yet be regarded as an established causal chain.

**Keywords:** Pacific Decadal Oscillation; East Asian summer rainfall; internal variability; western Pacific subtropical high; ENSO; moisture convergence; CMIP6

## 1 Background and objectives

East Asian summer rainfall is influenced by SST anomalies, large-scale circulation and regional moisture transport. The PDO is an important statistical description of North Pacific SST variability, and its low-frequency changes have been linked to the East Asian summer monsoon and rainfall over eastern China. Yu (2013) discussed the correspondence between decadal PDO and monsoon variations. Dong (2016) examined intraseasonal differences and subtropical-high configurations in non-ENSO years. Building on these studies, our project proposal outlined contrasting positive and negative PDO phases: the positive phase was associated with a dry–wet–dry pattern from northern to central to southern eastern China, with the opposite pattern in the negative phase. We use this tripole as a reference for comparing historical rainfall patterns and selecting members, before examining its future behaviour.

Newman et al. (2016) showed that the PDO reflects several interacting processes and has no single fixed period. Signals from multiple ocean basins and the East Asia–Pacific teleconnection also affect rainfall (Zhang et al. (2018); Li et al. (2018)). The future rainfall study of Veiga and Yuan (2022) highlights ENSO as an important background influence, while Wu and Jiang (2024) found that the PDO–eastern China rainfall relationship can vary with the warm-climate background.

Global warming changes background SST, atmospheric thermodynamic conditions and circulation, potentially altering these statistical relationships. The climate-model chapter by Reichle (2023) and the overview by Liu et al. (2024) provide context for models, scenarios and variability at different time scales. Lehner and Deser (2023) emphasise the importance and predictive limits of internal variability. Comparisons across initial-condition members are therefore needed when interpreting internal variability and externally forced responses.

The study proceeded in two stages. We first examined MIROC6 SST and rainfall. Because its rainfall composites did not show a robust, common direction of change, we then analysed ACCESS-CM2 to assess whether another model showed similar member differences and to investigate their temporal and circulation-related context.

We address four questions. First, can MIROC6 and ACCESS-CM2 reproduce the PDO SST pattern and associated rainfall distribution? Second, do member differences obscure a common future response? Third, can power spectra help explain the time scales of PDO phases? Fourth, can the position and interannual variability of the WPSH provide a circulation-based explanation? Summer rainfall over eastern China and neighbouring areas represents the hydrological response associated with the East Asian summer monsoon; we do not calculate a separate, unified monsoon-intensity index.

## 2 Data and study design

### 2.1 Observational references and reanalyses

We use monthly ERSSTv4 SST and the GPCC Full Data Monthly v2018 precipitation product at 0.5° resolution for the historical comparison, 1900–2014. ERSSTv4 is a reconstructed SST product and GPCC is a land-only gridded product based on rain gauges. Accordingly, “observations” refers to these gridded reference datasets, rather than direct continuous measurements at every grid cell. Dataset descriptions are provided by Huang et al. (2015) and Schneider et al. (2018).

The WPSH-position analysis uses monthly 500 hPa geopotential height from NCEP/NCAR Reanalysis 1 for 1948–2014. Its overlap with the PDO classification includes 27 positive-phase and 36 negative-phase summers. The WPSH-variability analysis uses global monthly 850 hPa winds from ERA5 at 0.25° and NCEP/NCAR at 2.5°, covering 42 summers in 1979–2020. These reanalyses are described by Hersbach et al. (2020) and Kalnay et al. (1996).

### 2.2 Models, members and scenarios

MIROC6 and ACCESS-CM2 are CMIP6 models. The initial MIROC6 analysis was followed by ACCESS-CM2 to examine member differences and extend the circulation diagnostics; we do not assume that ACCESS-CM2 necessarily simulates rainfall better. Model and scenario descriptions follow Tatebe et al. (2019), Bi et al. (2020), Eyring et al. (2016) and O'Neill et al. (2016).

|Analysis stage|Members|Experiments and periods|Main data and diagnostics|
|---|---|---|---|
|Initial MIROC6 analysis|r10i1p1f1|Historical, 1900–2014|tos and pr; ERSSTv4/GPCC comparison|
|MIROC6 historical ensemble|r1–r10, all i1p1f1|Historical, 1900–2014|SST EOF, PC1, rainfall composites and ensemble variance|
|MIROC6 future comparison|r1, r5, r9|SSP126, SSP245, SSP370, SSP585; 2015–2100|Three members per scenario|
|ACCESS-CM2 SST and rainfall|r1–r5, all i1p1f1|Historical 1900–2014; SSP245/585 2015–2100|tos and pr|
|ACCESS-CM2 spectra|Historical r1–r5; future r2, r3, r5|As above|Saved monthly PDO PC1|
|ACCESS-CM2 WPSH position|r1, r2, r5|Historical and future periods as above|500 hPa zg|
|ACCESS-CM2 WPSH variability|r1, r2, r5|Concatenated 1900–2100 record for each scenario|Global 850 hPa ua and va|

Member selection was based on historical rainfall before examining future scenarios. We visually compared each historical rainfall composite with the observational panel, using the dry–wet–dry configuration across northern, central and southern eastern China as the reference. This led to the selection of MIROC6 r1, r5 and r9, and ACCESS-CM2 r1, r2 and r5. The comparison focused on the relative positions of dry and wet anomalies and the rain-band structure, rather than SST EOF similarity. It was a qualitative regional-pattern selection: the selected members still show rain-band displacement and are not the three best fits according to a grid-by-grid statistical ranking.

The three MIROC6 members are used in all four future scenarios. The three ACCESS-CM2 members are used for the subsequent WPSH and moisture-related mechanism analysis. The completed five-member ACCESS-CM2 SST and rainfall results are retained to show the broader member spread. Future spectral analysis uses the previously analysed r2, r3 and r5 subset, which is distinct from the rainfall-selected circulation subset.

MIROC6 future analysis covers SSP126, SSP245, SSP370 and SSP585, whereas ACCESS-CM2 covers SSP245 and SSP585. These are external-forcing scenarios. We do not select years by the crossing of global mean warming levels of 1.5°C or 2°C, and therefore do not equate a scenario with a fixed warming level.

### 2.3 Analysis sequence and data matching

The first stage established the SST EOF–PDO phase–summer rainfall workflow in MIROC6 and extended it to ten historical members and four future scenarios. The second stage repeated the SST, phase and rainfall analyses in ACCESS-CM2, then added spectra, 500 hPa height and 850 hPa winds to investigate the context of the rainfall differences. Both stages use ERSSTv4 and GPCC as references and are presented separately.

For the mechanism analysis, SST, rainfall and winds are matched to the same ACCESS-CM2 member and scenario. The observational analysis uses common years across ERSSTv4, GPCC and ERA5/NCEP so that the variables represent the same period.

## 3 Methods

### 3.1 North Pacific EOFs and the PDO index

Monthly SST is selected over 20°–60°N, 110°–250°E. We remove the grid-cell linear trend and monthly climatology, then perform EOF analysis with √cosφ latitude weighting. PC1 is scaled to unit variance and EOF1 defines the PDO in this study. Its sign is aligned so that the core region, 35°–45°N, 160°–200°E, is cold in the positive PDO phase. The plotted SST pattern is the regression/covariance pattern against standardised PC1, expressed in SST units rather than as a dimensionless eigenvector. EOFs are calculated with the eofs package described by Dawson (2016).

MIROC6 uses previously interpolated regular-grid data. Native-grid ACCESS tos is interpolated to a 2° regular grid using spherical nearest-neighbour distance weighting, and rainfall is interpolated to the GPCC 0.5° grid. Detrending, climatology calculation and EOF analysis are performed separately for the historical period and each future scenario. We do not additionally subtract global mean SST. Future and historical EOF1 are not guaranteed to represent exactly the same physical mode; substantial pattern changes require separate consideration when interpreting index comparisons.

### 3.2 Phase classification and rainfall composites

We apply a centred 108-month running mean to standardised monthly PC1. The sign of its June–August (JJA) mean defines each summer as positive or negative PDO. There are 107 classifiable historical summers (1904–2010) and 78 future summers (2019–2096), with endpoints determined by the running window and missing-value treatment. Classification uses a zero threshold, rather than the ±1 standard deviation event criterion considered in the original proposal. Unsmoothed monthly PC1 is retained for spectral analysis.

Observed monthly precipitation totals are divided by the number of days in the month to obtain mm/day; model pr is converted from kg m⁻² s⁻¹ to the same unit. The three summer months are averaged with equal weights, and each analysis period's summer climatology is removed. The result is a summer mean rainfall-rate anomaly, rather than accumulated summer rainfall. We define

$$
D(x)=\overline{P'(x)\mid PDO+}-\overline{P'(x)\mid PDO-}.
$$

A positive D means wetter conditions in the positive PDO phase relative to the negative phase; it does not mean an increase in future mean rainfall. Rainfall anomalies are not linearly detrended, so differences in the timing of positive and negative phases within the future period may include a contribution from the forced rainfall trend. ACCESS rainfall uses the GPCC land mask. MIROC6 rainfall figures also use the GPCC valid-coverage mask, with ocean shading hidden along the Natural Earth 1:50 million coastline.

White dots in rainfall composites indicate grid-cell p<0.1 as a local comparison. They do not establish significance across an entire region because full spatial and temporal dependence has not been accounted for.

### 3.3 Member differences and future changes

SST patterns and rainfall composite differences D are calculated for individual historical members. Their sample variance, with denominator n−1, describes ensemble spread. Individual fields show the response distribution, whereas variance fields describe its spatial dispersion. Historical rainfall patterns are compared with observations, and future changes are paired with the same member's historical result.

Historical PDO-pattern correlations are area-weighted. Rainfall and future-field spatial correlations use unweighted Pearson correlations over common valid grid cells. These definitions are distinguished in the tables. Future changes are calculated as

$$
\Delta D_{s,m}(x)=D_{s,m}(x)-D_{hist,m}(x),
$$

where s denotes scenario and m denotes member. ACCESS-CM2 changes are calculated separately for SSP245 minus historical and SSP585 minus historical, using matched members.

### 3.4 PDO power spectra

Following the spectral-analysis approach of Veiga et al. (2020), we calculate power spectra of standardised monthly PC1 without the nine-year running mean, using five-point Daniell smoothing. An AR(1) red-noise background is used following Gilman et al. (1963). We search for dominant peaks between two years and one-third of the record length and report the peak period and the variance fraction in its neighbouring band.

“Cycle energy” in the figures means peak-band variance or its fraction, rather than physical energy. Because each series is standardised and the selected bands differ, these quantities describe temporal structure and are not used to infer absolute PDO amplitude.

### 3.5 WPSH contours at 500 hPa

JJA 500 hPa geopotential height is composited for the same PDO-phase years used in the rainfall analysis. Following the contour diagnostic of Dong (2016), we first examine the fixed 5870 gpm contour. Our analysis retains all ENSO states, unlike that study's non-ENSO-year selection. CMIP6 zg is already a height in metres and is not divided again by gravitational acceleration.

To compare fields with different mean states, we use an equivalent-area threshold. In the NCEP 1948–2014 climatology, the cosine-latitude-weighted fraction of 10°–40°N, 110°–180°E above 5870 gpm is 0.31766. For each member and experiment, a threshold Tm is selected from its own climatology to match this fraction. Positive and negative phases within each dataset share Tm. This procedure matches climatological area; it does not add a uniform height correction to the model.

The western boundary is the westernmost grid-cell longitude meeting the threshold within 10°–40°N, 100°–180°E; it is missing if no cell qualifies. This is a discrete grid-cell diagnostic, without identifying the connected main WPSH body or interpolating an exact western ridge point. Area matching helps compare relative shape, but it fixes the climatological enclosed area by definition and therefore cannot demonstrate an increase in mean WPSH area.

### 3.6 A streamfunction-based WPSH index at 850 hPa

Following Yang et al. (2022), rotational winds and streamfunction are calculated from global 850 hPa winds. We then apply √cosφ-weighted EOF analysis to summer streamfunction over 10°–40°N, 110°–180°E. The sign is aligned using streamfunction over 15°–25°N, 120°–150°E, so that larger index values indicate a stronger WPSH circulation.

ERA5/NCEP JJA series are linearly detrended for 1979–2020. For ACCESS, a quadratic trend is removed separately for each calendar month from the concatenated 1900–2100 record of each scenario. JJA means and full-period EOFs are then calculated. The index uses a fixed 1900–2014 mean and standard deviation:

$$
I(t)=\frac{PC1(t)-\overline{PC1}_{1900-2014}}{s_{1900-2014}},\qquad I>1.5\ \text{denotes a strong event}.
$$

The historical and future windows contain 115 and 86 years, respectively, so we compare standard deviations, event counts and event frequencies. Missing winds are spatially extended to permit the global calculation. EOFs are fitted separately for each concatenated scenario, with the corresponding historical segment used for standardisation. Historical segments shared by the two scenarios are not treated as independent samples.

## 4 Initial MIROC6 analysis: historical ensemble and future scenarios

### 4.1 From a single-member workflow to an ensemble comparison

We first established the SST EOF, PDO-phase and rainfall-composite workflow with MIROC6 r10i1p1f1 and then extended it to ten historical members. The following sections present patterns, time series and rainfall composite differences for the historical and future periods. ERSSTv4/GPCC panels provide the historical reference.

### 4.2 Ten historical members and observations

Historical EOF1 explains 24.6%–29.0% of the variance across the ten members, compared with approximately 20.5% in ERSSTv4. Most members retain a broad contrast between cold central North Pacific SST and warmer eastern and northern regions, although the cold centre's location and magnitude differ (Figure 1). A larger explained-variance fraction indicates the importance of EOF1 within that dataset, not necessarily better agreement with observations.

![Figure 1 MIROC6 historical PDO patterns](figure01)

**Figure 1. Historical PDO SST patterns in ten MIROC6 members and observations, with ensemble variance.** Period: 1900–2014; r1–r10 and ERSSTv4. Shading shows the SST regression/covariance pattern against standardised PC1 (°C), with a common scale for members and observations. Spread is the sample variance of the ten model members (ddof=1; °C²), shown on a separate scale; observations are excluded from this calculation. Panel titles give EOF1 explained variance.

Figure 2 shows monthly PC1 and its nine-year running mean. Phase duration and transition years vary across members, so the same classification rule selects different rainfall samples. Freely evolving historical simulations need not reproduce observed PDO peaks in the same years; year-by-year synchronisation is not a measure of prediction skill here. Because each series is separately standardised, plotted PC1 amplitudes do not measure absolute SST anomaly strength across datasets.

![Figure 2 MIROC6 historical PDO time series](figure02)

**Figure 2. Historical PDO time series in ten MIROC6 members and observations.** Period: 1900–2014. The first ten panels show r1–r10 and the bottom-left panel shows ERSSTv4. Red and blue shading denotes positive and negative standardised monthly PC1; black lines show the centred 108-month running mean. The observational and member panels have the same dimensions, title format, axis limits, units and legends.

Rainfall composites differ more strongly across members than the visual differences in SST patterns, and the same region can have anomalies of opposite signs (Figure 3). The observational rainfall pattern has regional contrasts and cannot be reduced to uniform wetting across southern China. The spread panel shows sensitivity to member selection, while the observational panel provides a reference for the geographical pattern.

![Figure 3 MIROC6 historical rainfall composites](figure03)

**Figure 3. Historical rainfall composite differences in ten MIROC6 members and observations, with ensemble variance.** Period: 1900–2014; r1–r10 and the ERSSTv4-phase/GPCC reference. Shading is positive-minus-negative PDO-phase JJA rainfall anomaly (mm/day). Spread is the ten-member sample variance in (mm/day)², excluding observations. Only valid GPCC land areas are shown; ocean shading is hidden using the Natural Earth 1:50 million coastline.

For example, r1 has 44/63 positive/negative summers, r5 has 68/39 and r10 has 62/45. These sample differences and member-specific backgrounds jointly influence the composites, reinforcing the need for an ensemble comparison.

### 4.3 Three members under four future scenarios

Historical rainfall comparisons with observations led to the selection of r1, r5 and r9, with attention to the dry–wet–dry configuration and relative anomaly locations. SST and rainfall were then recalculated under SSP126, SSP245, SSP370 and SSP585. These members track future changes in the selected historical patterns but do not represent the full ten-member future distribution. EOF1 explains approximately 21.2%–32.0% of variance in Figure 4. Since EOFs are calculated separately, scenario comparisons must distinguish changes in spatial mode from changes in the strength of a common mode.

![Figure 4 MIROC6 future PDO patterns](figure04)

**Figure 4. Future PDO SST patterns in three MIROC6 members under four scenarios.** Period: 2015–2100. Rows show SSP126, SSP245, SSP370 and SSP585; columns show r1, r5 and r9. Shading is the SST regression/covariance pattern against each combination's standardised PC1 (°C). Titles give EOF1 explained variance.

The PC1 series in Figure 5 correspond to Figure 4, and their black running-mean curves determine PDO-phase years. Differences in phase evolution should be considered alongside the rainfall patterns in Figure 6. Separately standardised PC1 series cannot alone establish a future increase in absolute PDO amplitude.

![Figure 5 MIROC6 future PDO time series](figure05)

**Figure 5. Future PDO time series in three MIROC6 members under four scenarios.** Period: 2015–2100; panel arrangement follows Figure 4. Red and blue shading shows standardised monthly PC1; black lines show the centred 108-month running mean. Years affected by the running-mean boundaries are excluded from phase classification.

Figure 6 shows each combination's positive-minus-negative rainfall composite, based on its own phase years and 2015–2100 rainfall climatology. It compares future dry and wet patterns; it is not a future-minus-historical difference.

![Figure 6 MIROC6 future rainfall composites](figure06)

**Figure 6. Positive-minus-negative PDO-phase rainfall composites in three MIROC6 members under four scenarios.** Period: 2015–2100; arrangement follows Figure 4; units are mm/day. Only land is shown, using GPCC valid coverage and the Natural Earth 1:50 million coastline. D>0 means wetter conditions in the positive than in the negative PDO phase, not an increase in future mean rainfall relative to the historical period.

### 4.4 Findings and transition to ACCESS-CM2

MIROC6 reproduces broadly similar SST structures, but rainfall composites differ substantially across members and do not show a common direction across the four future scenarios. We therefore turned to ACCESS-CM2 to examine historical rainfall, future member differences and circulation, asking whether the same issue appears in another model.

## 5 ACCESS-CM2: historical performance and future changes

The ACCESS-CM2 analysis follows the same North Pacific EOF1, nine-year-smoothed PDO-phase and JJA rainfall-composite framework. We first present SST and rainfall results for five members, before examining time scales and WPSH circulation to identify relationships that may help explain the rainfall differences.

### 5.1 PDO patterns, time evolution and rainfall

Historical PDO-pattern similarity to observations varies considerably across ACCESS members. Area-weighted spatial correlations are 0.760–0.844 for r1, r2, r3 and r5, but only 0.205 for r4 (Figure 7). The r4 leading mode is more localised near the Kuroshio Extension, suggesting that a fixed EOF1 rule may select dominant variability that differs from the typical PDO in some members. We retain the predefined EOF1 rule rather than switching modes after inspecting observational correlations.

![Figure 7 ACCESS historical PDO patterns](figure07)

**Figure 7. Historical PDO SST patterns in five ACCESS-CM2 members and observations.** Period: 1900–2014; r1–r5 and ERSSTv4. Panels show SST regression patterns, EOF1 explained variance and spatial correlations with observations, using the five-member SST dataset and the EOF1/linear-detrending procedure.

Figure 8 shows the corresponding PDO time series and the nine-year-smoothed signal used for rainfall classification. Phase years differ among members; their timing need not match observations and is not a direct measure of SST-pattern skill.

![Figure 8 ACCESS historical PDO time series](figure08)

**Figure 8. Historical PDO time series in ACCESS-CM2 and observations.** Period: 1900–2014; r1–r5 and ERSSTv4. Standardised monthly PC1 and its centred 108-month running mean are shown. The sign of the smoothed JJA mean classifies 107 valid summers in 1904–2010.

|Historical member|EOF1 variance (%)|PDO-pattern correlation with observations, area-weighted|Positive/negative summers|Rainfall D correlation with observations, unweighted|
|---|---:|---:|---:|---:|
|r1|17.0|0.844|62/45|−0.170|
|r2|16.1|0.764|57/50|−0.055|
|r3|21.2|0.760|54/53|0.204|
|r4|17.3|0.205|55/52|−0.228|
|r5|19.1|0.842|50/57|0.120|

Observed EOF1 explains 20.5% of the variance, with 53/54 positive/negative summers. Although r1 and r5 both have SST-pattern correlations above 0.84, their rainfall correlations are only −0.170 and 0.120. A realistic SST pattern therefore does not guarantee a realistic rainfall pattern. Rainfall correlations are calculated over common valid land grid cells.

![Figure 9 ACCESS historical rainfall composites](figure09)

**Figure 9. Historical rainfall composite differences in five ACCESS-CM2 members and observations.** Period: 1900–2014; r1–r5 and the ERSSTv4/GPCC reference. Shading shows positive-minus-negative PDO-phase JJA rainfall anomalies (mm/day), over land only. Where present, white dots indicate grid-cell Welch p<0.1, without adjustment for autocorrelation or multiple comparisons.

Visual comparison of the dry and wet patterns in Figure 9 led to the selection of r1, r2 and r5 for WPSH and moisture diagnostics, using the dry–wet–dry configuration as a regional reference. Wet centres remain displaced in some members, including southward shifts, and the domain-wide correlations do not identify this subset as statistically optimal. We retain all five members for the future SST and rainfall comparison before focusing on circulation in the three selected members.

### 5.2 Future mode comparability and rainfall changes

Future EOF1 changes substantially in some members. In SSP585, r3 and r4 have unweighted pattern correlations with observations of −0.402 and −0.303, respectively (Figure 10). The core-region sign convention is fixed, so these changes are not simply the arbitrary sign of an EOF. However, they cannot directly be called a PDO reversal: it is first necessary to establish whether future EOF1 still represents historical PDO variability or whether another mode has become dominant.

![Figure 10 ACCESS future PDO patterns](figure10)

**Figure 10. Future PDO SST patterns in five ACCESS-CM2 members under two scenarios.** Period: 2015–2100; SSP245 and SSP585, r1–r5. Each scenario is separately detrended and has its own climatology and EOF1. Pattern correlations are unweighted Pearson correlations over common valid cells, unlike the area-weighted historical metric.

Figure 11 shows the associated temporal evolution and low-frequency phases. The future classification window contains 78 summers in 2019–2096, with phase counts varying by member and scenario. Standardised PC1 and its running mean describe phase and time scale, rather than directly establishing changes in physical amplitude.

![Figure 11 ACCESS future PDO time series](figure11)

**Figure 11. Future PDO time series in five ACCESS-CM2 members under two scenarios.** Period: 2015–2100; SSP245 and SSP585, r1–r5. Panels show standardised monthly PC1 and its centred nine-year running mean, based on the EOF1 of that scenario and member.

|Scenario|Member|EOF1 variance (%)|PDO-pattern correlation with observations, unweighted|Positive/negative summers|Spatial correlation of future D with its historical D|
|---|---|---:|---:|---:|---:|
|SSP245|r1|15.79|0.696|38/40|−0.089|
|SSP245|r2|15.05|0.418|41/37|−0.086|
|SSP245|r3|18.53|0.611|36/42|0.234|
|SSP245|r4|16.47|0.511|39/39|−0.126|
|SSP245|r5|15.46|0.557|40/38|0.131|
|SSP585|r1|16.35|0.423|30/48|0.333|
|SSP585|r2|17.99|0.734|45/33|−0.346|
|SSP585|r3|18.06|−0.402|50/28|0.153|
|SSP585|r4|18.96|−0.303|45/33|−0.124|
|SSP585|r5|19.33|0.453|30/48|0.191|

The final column compares future and historical rainfall composites for the same member over common valid land cells. Correlations range from −0.126 to 0.234 for SSP245 and from −0.346 to 0.333 for SSP585, indicating that historical rainfall configurations cannot be directly extrapolated into the future.

![Figure 12 ACCESS future rainfall composites](figure12)

**Figure 12. Future rainfall composite differences in five ACCESS-CM2 members under two scenarios.** Period: 2015–2100; SSP245 and SSP585, r1–r5. Shading is positive-minus-negative PDO-phase JJA rainfall anomaly (mm/day), over land only. Where present, white dots indicate grid-cell p<0.1 without adjustment for autocorrelation or multiple comparisons.

Figure 12 has no common anomaly configuration across all members. After subtracting each member's historical composite in Figure 13, changes still vary by region and member. These results do not support a uniform strengthening or weakening of PDO-related rainfall under global warming.

![Figure 13 ACCESS future minus historical rainfall composites](figure13)

**Figure 13. Future-minus-historical changes in ACCESS-CM2 rainfall composite differences.** The upper and lower rows show SSP245 and SSP585; columns show r1–r5. Shading is each member's future (2015–2100) positive-minus-negative composite minus its historical (1900–2014) composite, in mm/day. All ten panels share a colour scale. Each scenario is paired with the historical composite of the same member.

## 6 PDO time scales in ACCESS-CM2

### 6.1 Time scales and phase persistence

To place the rainfall differences in context, we examine PDO time scales. Nine-year-smoothed phase classification depends on low-frequency persistence. If members distribute variance differently across frequency bands, the same smoothing window can produce different lengths of positive and negative phases. Power spectra therefore help describe the temporal structure of composite samples.

Veiga et al. (2020) analysed spatial patterns, temporal coefficients and spectra together. We follow this approach by using PC1 spectra to complement the temporal interpretation of member differences.

### 6.2 Spectral results

![Figure 14 Historical PDO spectra](figure14)

**Figure 14. Historical PDO power spectra in observations and ACCESS-CM2.** Period: 1900–2014; ERSSTv4 and r1–r5. Spectra use standardised monthly PC1 without nine-year smoothing. Red-noise thresholds are approximate pointwise thresholds and selected peak bands differ across series. Model data follow the EOF1/linear-detrending procedure.

![Figure 15 Future PDO spectra](figure15)

**Figure 15. Future PDO power spectra in ACCESS-CM2.** Period: 2015–2100; SSP245 and SSP585, with the spectral subset r2, r3 and r5. Spectra use standardised monthly PC1 without nine-year smoothing. Red-noise thresholds are approximate pointwise thresholds and peak bands differ across series. Data follow the EOF1/linear-detrending procedure.

|Series|Dominant peak (years)|Pointwise threshold reached|Periods spanned by the integration band (years)|Peak-band variance (%)|
|---|---:|---|---|---:|
|ERSSTv4|28.75|95%|14.38–57.50|22.85|
|Historical r1|10.45|90%|9.58–14.38|17.54|
|Historical r2|38.33|95%|28.75–57.50|28.14|
|Historical r3|38.33|95%|28.75–57.50|37.91|
|Historical r4|38.33|95%|28.75–57.50|35.66|
|Historical r5|28.75|95%|16.43–57.50|40.61|
|SSP245 r2|28.67|Background only|28.67–43.00|7.32|
|SSP245 r3|28.67|90%|21.50–43.00|18.93|
|SSP245 r5|2.21|95%|2.05–2.46|10.18|
|SSP585 r2|28.67|95%|28.67–43.00|16.67|
|SSP585 r3|28.67|Background only|28.67–43.00|7.65|
|SSP585 r5|28.67|Background only|17.20–43.00|14.00|

“Background only” means that the peak exceeds the background but not the 90% threshold. The 38.33-year peaks in historical r2–r4 are exactly one-third of the 115-year record, and the 28.67-year peaks in several future series are one-third of the 86-year record. They lie at the upper search bound and may reflect record length, frequency resolution and the search rule; they should not be read as precise intrinsic oscillation periods.

For the common r2/r3/r5 subset, mean selected peak-band variance fractions are 35.55% historically, 12.14% in SSP245 and 12.77% in SSP585. This describes a change in the selected bands' fractions of standardised total variance. The bands differ, and SSP245 r5 has a peak near 2.21 years, so these averages cannot directly establish a decline in absolute decadal PDO amplitude. Spectra are used to compare temporal structure rather than quantitatively attribute rainfall changes.

## 7 WPSH position under different PDO phases

### 7.1 From a fixed contour to an equivalent-area contour

The NCEP 5870 gpm western boundary is 125°E in the positive PDO phase and 135°E in the negative phase, a descriptive westward difference of approximately 10° in the phase composites.

Historical ACCESS-CM2 regional mean height biases are approximately −20.9, −20.2 and −16.7 gpm for r1, r2 and r5. At the fixed 5870 gpm threshold, some historical members have no contour, whereas future contours approach the western edge of the diagnostic domain. We therefore match each dataset's climatological enclosed area to the observational fraction before comparing relative position and shape.

### 7.2 Equivalent-area results

![Figure 16 Equivalent-area WPSH contours](figure16)

**Figure 16. WPSH contours by PDO phase using equivalent-area thresholds.** NCEP: 1948–2014; ACCESS historical: 1900–2014; future: 2015–2100; r1, r2 and r5. Each model dataset uses its own climatological equivalent-area threshold Tm, while the observational threshold remains 5870 gpm. This is not a uniform additive height-bias correction.

|Period|Member|Tm (gpm)|Positive-phase western boundary (°E)|Negative-phase western boundary (°E)|Positive relative to negative phase|
|---|---|---:|---:|---:|---|
|Historical|r1|5856.6|137.8|134.1|Eastward|
|Historical|r2|5855.9|139.7|134.1|Eastward|
|Historical|r5|5860.1|134.1|137.8|Westward|
|SSP245|r1|5912.2|135.9|134.1|Eastward|
|SSP245|r2|5912.4|128.4|137.8|Westward|
|SSP245|r5|5918.2|132.2|137.8|Westward|
|SSP585|r1|5932.1|141.6|135.9|Eastward|
|SSP585|r2|5933.1|143.4|113.4|Eastward|
|SSP585|r5|5938.9|132.2|143.4|Westward|

Equivalent-area contours improve comparability across mean states, but the phase-related western-boundary difference remains member-dependent. Historical r1 and r2 shift eastward, whereas r5 shifts westward, and future results also lack a common direction. The approximately 30° difference in SSP585 r2 may involve contour-shape changes and a change in which region supplies the westernmost grid cell. Without selecting a connected WPSH body, it is not interpreted as a displacement of the entire high. These results motivated the following analysis of interannual WPSH circulation variability.

## 8 WPSH variability, moisture and rainfall

### 8.1 The WPSH index in reanalyses

ERA5 streamfunction EOF1 explains approximately 77.86% of regional summer variance, and EOF2 explains 9.12%. PC1 correlates at 0.953 with the regional mean streamfunction. Strong events occur in 1995, 1998, 2010 and 2020 (Figure 17). For NCEP/NCAR, EOF1 explains approximately 75.85% and strong events occur in 1988, 1998, 2010 and 2020. The broad modes agree, but threshold-event lists are not identical, showing sensitivity of borderline events to data and processing.

![Figure 17 ERA5 WPSH EOF and events](figure17)

**Figure 17. ERA5 WPSH streamfunction EOF and strong events.** Global monthly 850 hPa winds at 0.25° resolution; 42 summers in 1979–2020. The index describes interannual WPSH circulation variability and complements the 500 hPa contour composites. Strong events exceed 1.5 in the index standardised over the reanalysis reference period.

Yang et al. (2022) investigated WPSH variability under warming. Following this line of analysis, we compare three ACCESS-CM2 members under two scenarios.

### 8.2 Three ACCESS-CM2 members under two scenarios

![Figure 18 ACCESS WPSH variability and event comparison](figure18)

**Figure 18. Historical and future WPSH variability and strong-event frequency in ACCESS-CM2.** Members r1, r2 and r5 under SSP245/SSP585; analysis spans 1900–2100, with a 1900–2014 standardisation baseline. This index describes interannual circulation variability and complements the 500 hPa contour diagnostic. Strong events exceed 1.5 relative to the historical baseline.

|Scenario|Member|EOF1 variance (%)|Future standard-deviation change|Historical/future event count|Historical/future event frequency|
|---|---|---:|---:|---:|---:|
|SSP245|r1|76.02|+19.98%|5/12|4.35%/13.95%|
|SSP245|r2|73.15|+2.41%|8/8|6.96%/9.30%|
|SSP245|r5|72.50|+4.39%|9/10|7.83%/11.63%|
|SSP585|r1|74.30|+16.65%|5/11|4.35%/12.79%|
|SSP585|r2|73.55|+15.83%|9/10|7.83%/11.63%|
|SSP585|r5|74.82|+27.34%|9/12|7.83%/13.95%|

Annual indices for all six combinations are shown in Appendix Figure 23. Future standard deviations and event frequencies are higher in every combination. SSP245 r2 has eight events in each period, but its future frequency is greater because the future window is shorter. Compared with the rainfall phase composites, this index shows a more consistent direction of change within the analysed samples. However, r1 has a larger standard-deviation increase in SSP245 than SSP585, so the magnitude does not increase monotonically with forcing in every member.

The two methods used to fill missing winds produce almost identical indices and identical strong-event years for all six combinations, indicating little sensitivity to this preprocessing choice in the present results.

These combinations come from three members of one model and partly share historical data. They describe overall interannual WPSH fluctuations and cannot be directly converted into an increase in PDO influence on rainfall.

### 8.3 Interpreting the future increases

All six standard-deviation point estimates increase, but the clearer increase is concentrated in SSP585 r5. Event-frequency increases are clearer in r1 under both scenarios. Other combinations retain substantial uncertainty. We therefore treat the common direction as a clue to future circulation change; detailed intervals are shown in Appendix Figure 25.

### 8.4 Matched data and mechanism-analysis methods

The mechanism analysis uses the WPSH index defined above. The primary observational window is 1979–2014, comprising 36 summers shared by ERSSTv4, GPCC and ERA5. NCEP is also examined for the same years and for 1948–2014 to assess period and dataset dependence.

ACCESS-CM2 uses historical, SSP245 and SSP585 data for r1, r2 and r5, matching SST, rainfall and WPSH within each member. The historical WPSH index is taken from the historical segment of the SSP245-concatenated calculation; future PDO indices use each scenario's own EOF1.

Unsmoothed JJA PDO is paired with contemporaneous WPSH and rainfall. Series are detrended and standardised over their common years. To account for ENSO, regressions include preceding-winter and contemporaneous-summer Niño3.4 indices calculated from the corresponding equatorial Pacific SST dataset.

The fixed land-rainfall regions are the Yangtze region (27°–33°N, 110°–122°E), South China (20°–27°N, 105°–120°E) and North China (33°–40°N, 110°–120°E). These are geographical diagnostic boxes, not exact drainage basins. We use the GPCC 0.5° land mask and latitude-area weights, interpolate model rainfall to the same grid, and retain all 2,591 land grid cells in the analysis domain. Ocean cells are excluded from rainfall statistics and shading.

Statistical treatment accounts for continuity between adjacent years and adjusts for multiple comparisons, following Newey and West (1987) and Benjamini and Hochberg (1995). The plotted 95% intervals are estimated by resampling blocks of consecutive years and describe uncertainty in the estimates.

### 8.5 The direct PDO–WPSH relationship

![Figure 19 Direct PDO WPSH association](figure19)

**Figure 19. Direct PDO–WPSH associations.** Left and right panels show results before and after controlling for ENSO. Horizontal lines indicate 95% intervals; filled points denote q<0.05 after multiple-comparison adjustment.

|Dataset and period|Partial correlation after controlling for ENSO|
|---|---:|
|ERA5, 1979–2014|−0.161|
|NCEP, 1979–2014|−0.096|
|NCEP, 1948–2014|−0.314|
|ACCESS historical r1|0.114|
|ACCESS historical r2|0.218|
|ACCESS historical r5|−0.062|

The recent observational PDO–WPSH relationship is weak, while the longer NCEP record gives a negative relationship. ACCESS historical r2 has a weak positive association, whereas r1 and r5 are inconsistent. Future partial correlations range from −0.225 to 0.212 without a common direction. Thus, PDO influence on the WPSH cannot be expressed as a fixed relationship applying to all periods and members.

The ERA5 WPSH has conditional correlations of 0.592 with preceding-winter Niño3.4 and −0.703 with contemporaneous Niño3.4. ENSO is therefore important for interpreting WPSH variability. This is consistent with the preceding-winter ENSO legacy and inter-basin connections discussed by Yang et al. (2022) and Xie et al. (2016). The ENSO-controlled PDO coefficient describes only the remaining association after removing these shared variations.

### 8.6 Downstream evidence: WPSH, moisture and land rainfall

![Figure 20 Circulation moisture and rainfall regression](figure20)

**Figure 20. Circulation, moisture transport and land rainfall.** Conditional regressions for 1979–2014, with PDO on the left and the ERA5 WPSH index on the right; controls follow the methods above. The upper row shows 850 hPa streamfunction and moisture transport; the lower row shows land rainfall. Black dots indicate q<0.05. Brown boxes mark the western-flank transport and Yangtze regions.

After controlling for PDO and preceding-winter and summer ENSO, the ERA5 WPSH–Yangtze rainfall partial correlation is **0.397**. The corresponding NCEP values are 0.303 for the same period and 0.165 for the longer record. The positive Yangtze association is clearer in recent ERA5; South China, North China and earlier-period results are weaker. Regional comparisons are shown in Appendix Figure 24.

Across three historical members and six future combinations of ACCESS-CM2, WPSH–Yangtze rainfall partial correlations are **all positive, ranging from 0.275 to 0.552**, and all meet the common significance criterion. This is one of the more consistent model results: PDO–WPSH associations vary across members, but WPSH–Yangtze rainfall associations retain the same direction. These nine combinations represent three members of one model.

A stronger WPSH is also associated with stronger northward 850 hPa moisture transport on its western flank, over 15°–25°N, 110°–125°E. Controlling for PDO and ENSO gives partial correlations of **0.550, 0.530 and 0.558** for ERA5, contemporaneous NCEP and long-period NCEP, respectively. This supports a role for western-flank transport, but whether moisture accumulates over the Yangtze region also requires a convergence diagnostic.

We therefore use NCEP winds, specific humidity and surface pressure across eight pressure levels from the surface to 300 hPa to calculate moisture transport and convergence, excluding below-ground layers. This monthly-mean diagnostic represents the main circulation transport but excludes submonthly weather disturbances, evaporation and storage, and is not a complete moisture budget.

![Figure 21 Column moisture transport and convergence](figure21)

**Figure 21. Vertically integrated moisture transport and convergence.** Upper panels show convergence regressions in shading and integrated transport as vectors. Lower panels show regional conditional correlations and 95% intervals. Filled points follow the adjusted criterion in Figure 19, which is distinct from the uncertainty-interval criterion.

The ERA5 WPSH–Yangtze convergence partial correlation is 0.306, but its interval spans zero. The corresponding contemporaneous and long-period NCEP values are 0.221 and −0.087, showing dataset and period sensitivity in this link. Convergence–rainfall relationships are more consistent: after additionally controlling for the WPSH, PDO and ENSO, partial correlations are **0.539, 0.565 and 0.564**. The first two combinations share the same contemporaneous moisture and rainfall data and differ only in the WPSH control index.

### 8.7 Time scale and relationship stability

After applying nine-year means to both series, the long-period NCEP PDO–WPSH partial correlation is −0.767, while recent ERA5 and NCEP values are 0.373 and 0.309. Their differing signs and large recent-period uncertainty show that low-frequency associations cannot simply replace interannual relationships.

PDO lead signals are unstable in the recent records, and including PDO did not improve recent out-of-sample fits; longer-period results differ. The present analysis therefore does not establish a reliable lead-prediction method.

For the connected PDO–WPSH–rainfall pathway, the ERA5 indirect-association estimate is −0.072 with an interval spanning zero, and signs differ across other datasets and members. The evidence is thus concentrated on the WPSH–rainfall link rather than a complete PDO–WPSH–rainfall causal chain.

### 8.8 From the proposal framework to the project findings

The proposal linked PDO phases, summer monsoon circulation and eastern China's dry–wet pattern in a single diagram. Our calculations separate that framework into individual links. Members with similar SST patterns can still have different rainfall patterns, whereas all nine historical or future ACCESS-CM2 combinations show positive WPSH–Yangtze rainfall partial correlations of 0.275–0.552. This shifts the explanation from differences across whole rainfall maps to a specific region and circulation relationship.

Moisture diagnostics add physical context: partial correlations are 0.530–0.558 between the WPSH and western-flank northward low-level transport, and 0.539–0.565 between Yangtze moisture convergence and rainfall. Together with six future WPSH standard-deviation point estimates increasing by 2.4%–27.3%, these findings suggest that future rainfall differences need to be understood through PDO phases, WPSH fluctuations and the location of moisture convergence. Figure 22 places these results alongside the proposal framework.

The contribution of this project is to connect model comparison, member spread and moisture diagnostics within one analysis, and identify the comparatively consistent WPSH–Yangtze rainfall relationship. PDO–WPSH associations remain sensitive to member, dataset and time scale, and WPSH–convergence associations are also less stable. The full diagram should therefore not be treated as a set of established one-way effects. The 500 hPa contour describes position, while the 850 hPa streamfunction index describes interannual circulation variation. Summer rainfall represents the monsoon-related hydrological response; no separate monsoon-intensity index was calculated.

The analyses compare SST, circulation and rainfall in matched annual records. Dataset and processing information is consolidated in Appendix B.

## 9 Discussion

### 9.1 From MIROC6 to the ACCESS-CM2 comparison

MIROC6 first showed that similar PDO SST structures do not imply a stable, common rainfall pattern. This motivated the ACCESS-CM2 comparison, which likewise showed that SST-pattern similarity cannot substitute for rainfall performance and that a single member cannot represent the entire model.

Both models require future rainfall to be interpreted in the context of member differences. Because ensemble sizes, future subsets and some processing choices differ, the comparison does not establish overall superiority of ACCESS-CM2 over MIROC6, nor does it quantitatively separate internal variability from external forcing.

### 9.2 What temporal and circulation diagnostics add

ACCESS-CM2 spectra show differences in low-frequency persistence and peak-band variance, potentially affecting which phase years are selected after nine-year smoothing. WPSH contours reveal sensitivity of position diagnostics to the background mean state, motivating streamfunction EOF1 as a further measure of interannual circulation variability.

A common direction in future WPSH-variability point estimates can coexist with member differences in PDO-conditioned rainfall. The former describes overall circulation fluctuations, while the latter describes mean differences under a particular low-frequency SST condition. Positive WPSH–Yangtze rainfall associations and the moisture diagnostics support a downstream interpretation, but the fraction of future rainfall variance attributable to WPSH changes has not been quantified. The results cannot directly be converted into a percentage increase in rainfall risk.

### 9.3 Scope of the conclusions

This project uses a limited number of models and members, and future EOFs are fitted separately. Further work could use a common spatial pattern, larger ensembles and equal-length periods. The common direction of WPSH changes also retains uncertainty and does not directly quantify future rainfall risk.

The next priorities are how PDO influences the WPSH and how WPSH variability translates into moisture convergence over the Yangtze region. These links are less stable than the WPSH–Yangtze rainfall relationship and require additional data and targeted model experiments.

## 10 Conclusions

Starting with historical and future MIROC6 rainfall maps, this project checked member differences in ACCESS-CM2 and then focused on the WPSH, moisture and Yangtze rainfall. The four questions posed at the outset lead to the following conclusions.

1. **0.205–0.844 in SST-pattern correlations contrasts with only −0.228–0.204 in rainfall-pattern correlations.** These historical ACCESS-CM2 results echo the initial MIROC6 finding: reproducing a similar PDO SST pattern is insufficient to reproduce eastern China's dry and wet distribution. MIROC6 EOF1 explained variance lies within 24.6%–29.0% across ten members, yet rainfall anomaly centres differ considerably. We therefore selected MIROC6 r1, r5 and r9, and ACCESS-CM2 r1, r2 and r5, using historical rainfall configurations relative to observations rather than SST patterns alone.

2. **2.4%–27.3% increases in WPSH standard deviation provide a common direction across all six future comparisons.** Neither model's rainfall composites show a consistent increase or decrease, but WPSH fluctuations and strong-event frequencies increase in all three ACCESS-CM2 members under both scenarios. Thus, disagreement among rainfall maps can coexist with a shared circulation change, making WPSH variability a useful focus for further interpretation. The increase is clearer in SSP585 r5, while other combinations remain more uncertain. These maps alone do not determine whether member differences conceal a particular forced rainfall trend.

3. **10.45–38.33 years is the range of historical dominant spectral peaks, showing different temporal structures across members.** The observational peak is approximately 28.75 years; most selected future peaks are near 28.67 years, whereas SSP245 r5 peaks near 2.21 years. A common nine-year smoothing window therefore retains different fractions of low-frequency variability and yields different phase durations and rainfall-composite samples. Spectra help explain the temporal aspect of member differences, but the peaks do not define a single fixed PDO period.

4. **9/9 historical or future ACCESS-CM2 combinations show positive WPSH–Yangtze rainfall associations, with partial correlations of 0.275–0.552.** ERA5 gives the same direction, with a partial correlation of 0.397. WPSH–western-flank northward moisture-transport correlations of 0.530–0.558 and moisture-convergence–rainfall correlations of 0.539–0.565 further support including circulation and moisture processes in rainfall interpretation. The project identifies the WPSH–Yangtze link as more consistent than the full PDO–rainfall relationship. The complete causal chain from PDO through the WPSH to rainfall remains unconfirmed.

![Figure 22 Research framework and main findings](figure22)

**Figure 22. PDO–East Asian summer monsoon framework and main findings.** The upper panels redraw the proposal's contrasting PDO-phase framework, including SST, circulation and the dry–wet tripole. Monsoon strength there is a proposal hypothesis, not a newly calculated index. Lower panels show project results: ERA5 for 1979–2014, NCEP for the same years and for 1948–2014, and nine ACCESS combinations from r1/r2/r5 historically and under two scenarios. PDO–WPSH associations control for preceding-winter and summer ENSO; WPSH–rainfall and WPSH–transport associations additionally control for PDO; convergence–rainfall associations also control for WPSH. Solid green links mark more consistent conditional relationships; dashed links mark proposal hypotheses or sensitive relationships. Arrows do not establish causality. The bottom row summarises the progression from MIROC6 findings through ACCESS comparison to the circulation–moisture interpretation.

**The main outcome is a progression from difficult-to-reconcile MIROC6 rainfall differences, through ACCESS-CM2 comparison, to a more focused explanation involving WPSH fluctuations, moisture transport and Yangtze rainfall.** We do not find a simple rule in which PDO phase determines future dry and wet conditions across all members. Instead, we identify a more consistent and specific circulation link within that broader relationship. The proposal framework now has quantitative support for some of its components, while the remaining PDO–WPSH uncertainty provides a clear target for further research.
