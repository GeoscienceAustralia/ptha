# Flood hazard categories

Create flood hazard categories from the peak flux, peak depth and speed. The
categories are "primarily" a function of the peak flux, but with further
constraints that ensure areas with high peak depth or speed are also viewed as
hazardous.

## Usage

Modify the script `compute_flood_hazard_categories.R` to point to the correct files. 

If doing calculations for JATWC marine warnings, you need to ensure that
calculations in `../jatwc_to_inundation/` have been completed (including the
marine warning maximum depth, which requires running a separate script).

```
# Compute flood hazard categories for 1/2500 84%
Rscript compute_flood_hazard_categories.R "1in2500_84pc"

# Compute flood hazard categories for 1/2500 16%
Rscript compute_flood_hazard_categories.R "1in2500_16pc"

# You can also compute flood hazard categories for marine warnings. Ensure
# calculations in `../jatwc_to_inundation/` are complete, INCLUDING the
# calculation of marine warning max depths.
Rscript compute_flood_hazard_categories.R "Gascoyne-Coast_marine_warning"
Rscript compute_flood_hazard_categories.R "Ningaloo-Coast_marine_warning"
Rscript compute_flood_hazard_categories.R "Pilbara-Coast-West_marine_warning"

```

To make a PNG plot showing the categories, you can do (e.g.)
```
Rscript -e "source('flood_hazard_categories_FB03.R'); make_flood_hazard_categories_png_plot()"
```
