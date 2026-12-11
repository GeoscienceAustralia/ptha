# Outputs from Geraldton to Onslow, WA tsunami inundation modelling project, 2025-2028

This folder contains outputs for Phase 4 of the WA tsunami inundation modelling
project. Results cover the region from Geraldton to Onslow (including Barrow
Island), although results at Geraldton are mainly provided for comparison with
Phase 1-3. 

The results were derived using 2 models to manage the computational effort.
1. Kalbarri to Coral Bay (including Geraldton)
  * Use this everywhere from Geraldton to Coral Bay, EXCEPT Carnarvon
2. Coral Bay to Onslow (including updates at Carnarvon).
  * Use this everywhere from Coral Bay to Onslow, AND at Carnarvon.
  * At Carnarvon we deliberately opened up an estuary (for conservatism), and applied a vertical offset to improve some onshore LiDAR, so model 2 is preferred here.
  * An offset was also applied to improve some onshore LiDAR at Coral Bay

Care must be taken to use the right model, depending on the site of interest.
For example, at Exmouth, model 2 has high resolution whereas model 1 is very
coarse. Conversely, at Kalbarri, model 1 has high resolution whereas model 2 is
very coarse.

At Coral Bay models 1 and 2 are similar, with small changes due to the
deliberate offset to the onshore LiDAR (in model 2) and differences in the
structure of each model. It would be reasonable to prefer model 2, or, to use
both and take the more conservative variant.

## Structure of the model output folders

All files are loaded in a QGIS session contained in the folder
`./QGIS_SESSION`. The same folder contains a backup copy of the QGIS session.

If the QGIS session doesn't work for you, or you'd rather use them in another
way, information on the files is provided below.

The model outputs are organised in a consistent way for each model, under
`./k2c` (for the Kalbarri to Coral Bay model, model 1) and `./c2o` for the
Coral Bay to Onslow model, model 2. Raster products typically include many tif
files, but for each we also provide a vrt file that can be used in GDAL based
open-source GIS (e.g. QGIS, R, ...) and will treat the tiles in unison.
* `arrival_time` contains arrival time (seconds post earthquake) for each source zone, including the minimum and scenario average arrival time.
  * For any scenario, the arrival time is defined as the time that the model first exceeds 1 cm above the background sea level. At any particular site, some scenarios may never meet this criteria - they do not record an arrival time. The minimum and average are derived from all scenarios that do record an arrival time.
* `domains_shapefile` contains a shapefile with boxes showing the model domains and their resolutions.
* `elevation_in_model_no_tidal_adjustment` contains the elevation in m AHD
* `elevation_in_model_with_tidal_adjustment` contains the elevation, adjusted so that 0 m corresponds to a local high tide.
* `elevation_source_file_index` contains information on the datasets used to make the elevation in different areas.
* `tidal_adjustment` contains the tidal adjustment (in m) used in the modelling, equivalent to assuming the tsunami occurs at a local high tide.
* `inundation_rate_logic_tree_mean` contains the modelled rate of inundation (events / year) at the logic-tree-mean.
* `inundation_rate_84pc` contains the modelled rate of inundation (events / year) at the 84th percentile epistemic uncertainty. For computational efficiency this is not provided on the global domains.
* `inundation_rate_16pc` contains the modelled rate of inundation (events / year) at the 16th percentile epistemic uncertainty. For computational efficiency this is not provided on the global domains.
* `jatwc_inundation_zones` contains the modelled no threat, marine warning and land warning zones for ATWS zones resolved by the model. It also contains rasters depicting the marine warning maximum stage (m AHD, and separately m above the background sealevel), the marine warning maximum speed (m/s), the marine warning maximum flux (m^2/s), the minimum jatwc-h95 statistic in the coastal zone that causes flooding (m), and marine warning maximum flood hazard categories.
* `max_depth_1in2500_84pc` and `max_depth_1in2500_16pc` contain the maximum depth (m) with exceedance-rate of 1/2500 (events/year) at the 84th and 16th percentile epistemic uncertainty. For computational efficiency results are only provided relatively near to the area of interest.
* `max_stage_AHD_1in2500_84pc` and `max_stage_AHD_1in2500_16pc` contain the maximum stage (m AHD) with exceedance-rate of 1/2500 (events/year) at the 84th and 16th percentile epistemic uncertainty. For computational efficiency results are only provided relatively near to the area of interest.
* `max_stage_above_background_sealevel_1in2500_84pc` and `max_stage_above_background_sealevel_1in2500_16pc` contain the maximum stage (m above the background sealevel, which varies spatially to approximate highest astronomical tide) with exceedance-rate of 1/2500 (events/year) at the 84th and 16th percentile epistemic uncertainty. For computational efficiency results are only provided relatively near to the area of interest.
* `max_speed_1in2500_84pc` and `max_speed_1in2500_16pc` contains the maximum speed (m/s) with exceedance-rate of 1/2500 (events/year) at the 84th and 16th percentile epistemic uncertainty. For computational efficiency results are only provided relatively near to the area of interest.
* `max_flux_1in2500_84pc` and `max_flux_1in2500_16pc` contains the maximum flux (m^2/s) with exceedance-rate of 1/2500 (events/year) at the 84th and 16th percentile epistemic uncertainty. For computational efficiency results are only provided relatively near to the area of interest.
* `flood_hazard_categories_1in2500_84pc` and `flood_hazard_categories_1in2500_16pc` contain flood hazard categories with an exceedance-rate of 1/2500 (events/year) at the 84th and 16th percentile epistemic uncertainties. Results are truncated to sites where elevation > 0m AHD, because the categories are not designed to be applied to sites that are usually inundated.

Separately we provide a folder `./ATWS_ZONES` which shows the tsunami warning zones used by JATWC.

## For more information

Code used for this project is in Geoscience Australia's ptha repository: `https://github.com/GeoscienceAustralia/ptha/tree/master/misc/WA_2025_2027`
* For the first half model, covering Kalbarri to Coral Bay, see the subfolder `kalbarri_2_coralbay`
* For the second half model, covering Coral Bay to Onslow (as well as Carnarvon with some updated elevation), see the subfolder `coralbay_2_onslow`

The flood hazard categories are described in AIDR (2017), https://knowledge.aidr.org.au/media/3518/adr-guideline-7-3.pdf
