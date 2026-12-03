# Flood hazard categories

Create flood hazard categories from the peak flux, peak depth and speed.

The categories used here are "primarily" a function of the peak flux, but with
further constraints that ensure areas with high peak depth or speed are also
viewed as hazardous.

Modify the script `compute_flood_hazard_categories.R` to point to the correct files. 

```
# Compute flood hazard categories for 1/2500 84%
Rscript compute_flood_hazard_categories "1in2500_84pc"

# You can also compute flood hazard categories for marine warnings. BUT then
# you need to ensure that the calculations in `../jatwc_to_inundation/` have
# already been completed, INCLUDING the calculation of marine warning max
# depths.

Rscript compute_flood_hazard_categories "Geraldton-Coast_marine_warning"
Rscript compute_flood_hazard_categories "Gascoyne-Coast_marine_warning"
Rscript compute_flood_hazard_categories "Ningaloo-Coast_marine_warning"

```
