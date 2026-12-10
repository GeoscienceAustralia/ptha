#
# Calculation of flood hazard categories, e.g.
#
#   # For 1/2500 84%
#   Rscript compute_flood_hazard_categories "1in2500_84pc"
#
#   # For 1/2500 16%
#   Rscript compute_flood_hazard_categories "1in2500_16pc"
#
#   # For marine warnings 
#   Rscript compute_flood_hazard_categories "Geraldton-Coast_marine_warning"
#   Rscript compute_flood_hazard_categories "Gascoyne-Coast_marine_warning"
#   Rscript compute_flood_hazard_categories "Ningaloo-Coast_marine_warning"
#
#
source('flood_hazard_categories_FB03.R')
input_par = commandArgs(trailingOnly=TRUE)[1]

# Consistent structure for output directory
output_dir = paste0('kalbarri2coralbay_flood_hazard_categories_', input_par)

if(input_par == "1in2500_84pc"){
    # Flood hazard categories associated with 1/2500 84% tsunami intensity

    # Find depth/speed/flux files. They must have the same length and be ordered in the same way.
    depth_files = Sys.glob("../probabilistic_inundation/kalbarri2coralbay_max_depth_1in2500_84pc/*.tif")
    speed_files = paste0("../probabilistic_inundation/kalbarri2coralbay_max_speed_1in2500_84pc/", gsub("depth", "max_speed", basename(depth_files)))
    vd_files = paste0("../probabilistic_inundation/kalbarri2coralbay_max_flux_1in2500_84pc/", gsub("depth", "max_flux", basename(depth_files)))

    # Get the elevation files matching the above - MUST BE IN AHD
    domain_index = gsub('.tif', '', unlist(lapply(strsplit(basename(depth_files), '_domain_index_'), function(x) x[2])), fixed=TRUE)
    elevation_ahd_files = paste0('../jatwc_to_inundation/elevation_in_model_no_tidal_adjustment/elevation0_domain_', domain_index, '.tif')

}else if(input_par == "1in2500_16pc"){
    # Flood hazard categories associated with 1/2500 16% tsunami intensity

    # Find depth/speed/flux files. They must have the same length and be ordered in the same way.
    depth_files = Sys.glob("../probabilistic_inundation/kalbarri2coralbay_max_depth_1in2500_16pc/*.tif")
    speed_files = paste0("../probabilistic_inundation/kalbarri2coralbay_max_speed_1in2500_16pc/", gsub("depth", "max_speed", basename(depth_files)))
    vd_files = paste0("../probabilistic_inundation/kalbarri2coralbay_max_flux_1in2500_16pc/", gsub("depth", "max_flux", basename(depth_files)))

    # Get the elevation files matching the above - MUST BE IN AHD
    domain_index = gsub('.tif', '', unlist(lapply(strsplit(basename(depth_files), '_domain_index_'), function(x) x[2])), fixed=TRUE)
    elevation_ahd_files = paste0('../jatwc_to_inundation/elevation_in_model_no_tidal_adjustment/elevation0_domain_', domain_index, '.tif')

}else if(endsWith(input_par, '_marine_warning')){
    # Flood hazard categories associated with a marine warning. 
    #
    # The start of input_par must then be the ATWS coastal zone as used in
    # directories in
    # ../jatwc_to_inundation/Inundation_zones/, e.g.
    #     input_par = 'Geraldton-Coast_marine_warning' 
    #     input_par = 'Gascoyne-Coast_marine_warning' 
    #     input_par = 'Ningaloo-Coast_marine_warning' 

    atws_coastal_zone = gsub('_marine_warning', '', input_par, fixed=TRUE)

    # Find depth/speed/flux files. They must have the same length and be ordered in the same way.
    depth_files = Sys.glob(paste0('../jatwc_to_inundation/Inundation_zones/', atws_coastal_zone, '/marine_warning_max_depth*.tif'))
    vd_files    = gsub('depth',  'flux', depth_files)
    speed_files = gsub('depth', 'speed', depth_files)

    if(length(depth_files) == 0) stop(paste0('Could not find depth files associated with ', input_par))

    # Get the elevation files matching the above - MUST BE IN AHD
    domain_index = gsub('.tif', '', unlist(lapply(strsplit(basename(depth_files), '_domain_'), function(x) x[2])), fixed=TRUE)
    elevation_ahd_files = paste0('../jatwc_to_inundation/elevation_in_model_no_tidal_adjustment/elevation0_domain_', domain_index, '.tif')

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
