#
# Quick calculation of flood hazard categories
#
source('flood_hazard_categories_FB03.R')
input_par = commandArgs(trailingOnly=TRUE)[1]

if(input_par == "") input_par = '1in2500_84pc'

if(input_par == "1in2500_84pc"){
    # Flood hazard categories associated with 1/2500 84% tsunami intensity
    #
    # Find depth/speed/flux files. They must have the same length and be ordered in the same way.
    depth_files = Sys.glob("kalbarri2coralbay_max_depth_1in2500_84pc/*.tif")
    speed_files = paste0("kalbarri2coralbay_max_speed_1in2500_84pc/", gsub("depth", "max_speed", basename(depth_files)))
    vd_files = paste0("kalbarri2coralbay_max_flux_1in2500_84pc/", gsub("depth", "max_flux", basename(depth_files)))

    # Get the elevation files matching the above - MUST BE IN AHD
    domain_index = gsub('.tif', '', unlist(lapply(strsplit(basename(depth_files), '_domain_index_'), function(x) x[2])), fixed=TRUE)
    elevation_ahd_files = paste0('../jatwc_to_inundation/elevation_in_model_no_tidal_adjustment/elevation0_domain_', domain_index, '.tif')

    output_dir = 'kalbarri2coralbay_flood_hazard_categories_1in2500_84pc'


}else if(input_par == 'geraldton_marine_warning'){
    # Flood hazard categories associated with a marine warning in the Geraldton Coast zone
    #
    # In this case we should create the depth files if they don't exist, using the stage and elevation files.

}else{
    stop(paste0('unknown input_par: ', input_par))
}

# Mask results at all elevation values below this AHD value. The idea is to
# concentrate the results in regions that are usually on land (but loosely
# speaking) because the flood hazard categories are not designed to apply in
# regions that are usually deep. We could be stricter about this (e.g.
# excluding sites below HAT), but that could be misleading for other reasons
# (e.g. unintentionally exclude many beaches).
MASK_ELEVATIONS_BELOW_AHD = 0.0

# Sanity checks
ldf = length(depth_files)
stopifnot((ldf > 0) & (length(vd_files) == ldf) & (length(speed_files) == ldf) & (length(elevation_ahd_files) == ldf) )
stopifnot(all(file.exists(depth_files) & file.exists(speed_files) & file.exists(vd_files) & file.exists(elevation_ahd_files)))

dir.create(output_dir, showWarnings=FALSE)

# Convert the data into a convenient structure for parallel execution
parallel_data = mapply(function(vd, depth, speed, elevation) list(vd=vd, depth=depth, speed=speed, elevation=elevation), 
    vd=vd_files, depth=depth_files, speed=speed_files, elevation=elevation_ahd_files, SIMPLIFY=FALSE, USE.NAMES=FALSE)

library(parallel)
MC_CORES=48
mclapply(parallel_data, function(x){
    vd = rast(x$vd)
    depth = rast(x$depth)
    speed = rast(x$speed)
    hazard_categories = compute_flood_hazard_categories(vd, depth, speed)

    # Skip if we have missing data for any input variable.
    hazard_categories[is.na(depth) | is.na(vd) | is.na(speed)] = NA

    # Mask out areas where the elevation is too small
    elevation_ahd = rast(x$elevation)
    hazard_categories[elevation_ahd < MASK_ELEVATIONS_BELOW_AHD] = NA

    output_file = paste0(output_dir, '/', gsub("_max_speed_", "_hazard_categories_", basename(x$speed)))
    writeRaster(hazard_categories, file=output_file, gdal=c('COMPRESS=DEFLATE'), overwrite=TRUE)
    return(0)
    }, 
    mc.cores=MC_CORES,  mc.preschedule=TRUE)
