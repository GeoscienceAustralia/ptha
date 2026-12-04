# The computed rasters with a flow quantity at an exceedance-rate/percentile were
# calculated using root-finding between specified lower and upper limits. They can
# be confusing to interpret near the lower-bound of the search space. Depending
# on the flow variable and root-finding tolerance, a value near the lower bound
# should be missing (i.e. reflecting no flow at the given exceedance-rate/percentile). 
#
# This script creates new rasters that are easier to interpret near the lower
# bounds. For the minimum stage, the maximum values (approaching zero from below) are tidied.
library(terra)
library(parallel)

raster_data_list = commandArgs(trailing=TRUE)[1]
if(length(raster_data_list)==0 || is.na(raster_data_list)) raster_data_list = '84pc'

if(raster_data_list == '16pc'){
    #
    # INPUTS, 16th percentile case
    #

    # Prepare inputs for flux with masking
    rasters_flux16 = Sys.glob('kalbarri2coralbay_highres_domains_max_flux_percentile_0.16_exrate_0.0004_hazard/*.tif')
    # Mask results wherever max-stage is NA -- entries must correspond to the same index in rasters_flux16
    mask_rasters_flux16 = gsub('max_flux', 'max_stage', rasters_flux16)

    # Prepare inputs for speed with masking
    rasters_speed16 = Sys.glob('kalbarri2coralbay_highres_domains_max_speed_percentile_0.16_exrate_0.0004_hazard/*.tif') 
    # Mask results wherever this raster is NA -- entries must correspond to the same index in rasters_speed16
    mask_rasters_speed16 = gsub('max_speed', 'max_stage', rasters_speed16)

    rasters_to_process = list(

        #
        # Max-depth rasters -- no need to limit because rasters only pickup values where depth is above 1 mm regardless.
        # (which is how the raster creation routines work in ../../swals)
        #
        max_depth = list(
            rasters = Sys.glob('kalbarri2coralbay_highres_domains_depth_percentile_0.16_exrate_0.0004_hazard/*.tif'),
            NA_below = 0.0, # We don't need to limit this, but it's handy to take advantage of the file renaming.
            output_dir = './kalbarri2coralbay_max_depth_1in2500_16pc',
            output_vrt =   'kalbarri2coralbay_max_depth_1in2500_16pc.vrt'),

        #
        # Max-stage rasters -- no need to limit because rasters only pickup values where depth is above 1 mm regardless
        # (which is how the raster creation routines work in ../../swals)
        #
        max_stage = list(
            rasters = Sys.glob('kalbarri2coralbay_highres_domains_max_stage_percentile_0.16_exrate_0.0004_hazard/*.tif'),
            NA_below = -999.0, # We don't need to limit this, but it's handy to take advantage of the file renaming.
            output_dir = './kalbarri2coralbay_max_stage_1in2500_16pc',
            output_vrt =   'kalbarri2coralbay_max_stage_1in2500_16pc.vrt'),

        #
        # Max-flux rasters
        #
        max_flux = list(
            rasters = rasters_flux16,
            mask_rasters = mask_rasters_flux16,
            output_dir = './kalbarri2coralbay_max_flux_1in2500_16pc',
            output_vrt =   'kalbarri2coralbay_max_flux_1in2500_16pc.vrt'),

        #
        # Max-speed rasters
        #
        max_speed = list(
            rasters = rasters_speed16,
            mask_rasters = mask_rasters_speed16,
            output_dir = './kalbarri2coralbay_max_speed_1in2500_16pc',
            output_vrt =   'kalbarri2coralbay_max_speed_1in2500_16pc.vrt')


    )

}else if(raster_data_list == '84pc'){
    #
    # INPUTS, 84th percentile case
    #

    # Prepare inputs for flux with masking
    rasters_flux84 = Sys.glob('kalbarri2coralbay_highres_domains_max_flux_percentile_0.84_exrate_0.0004_hazard/*.tif')
    # Mask results wherever this raster is NA -- entries must correspond to the same index in rasters_flux84
    mask_rasters_flux84 = gsub('max_flux', 'max_stage', rasters_flux84)

    # Prepare inputs for speed with masking
    rasters_speed84 = Sys.glob('kalbarri2coralbay_highres_domains_max_speed_percentile_0.84_exrate_0.0004_hazard/*.tif')
    # Mask results wherever this raster is NA -- entries must correspond to the same index in rasters_speed84
    mask_rasters_speed84 = gsub('max_speed', 'max_stage', rasters_speed84)

    rasters_to_process = list(

        #
        # Max-depth rasters -- no need to limit because rasters only pickup values where depth is above 1 mm regardless
        #
        max_depth = list(
            rasters = Sys.glob('kalbarri2coralbay_highres_domains_depth_percentile_0.84_exrate_0.0004_hazard/*.tif'),
            NA_below = 0.0, # We don't need to limit this, but it's handy to take advantage of the file renaming.
            output_dir = './kalbarri2coralbay_max_depth_1in2500_84pc',
            output_vrt =   'kalbarri2coralbay_max_depth_1in2500_84pc.vrt'),

        #
        # Max-stage rasters -- no need to limit because rasters only pickup values where depth is above 1 mm regardless
        #
        max_stage = list(
            rasters = Sys.glob('kalbarri2coralbay_highres_domains_max_stage_percentile_0.84_exrate_0.0004_hazard/*.tif'),
            NA_below = -999.0, # We don't need to limit this, but it's handy to take advantage of the file renaming.
            output_dir = './kalbarri2coralbay_max_stage_1in2500_84pc',
            output_vrt =   'kalbarri2coralbay_max_stage_1in2500_84pc.vrt'),

        # Neg-max-stage rasters -- not computed yet
        # Min stage rasters -- not computed yet

        max_flux = list(
            rasters = rasters_flux84,
            mask_rasters = mask_rasters_flux84,
            output_dir = './kalbarri2coralbay_max_flux_1in2500_84pc',
            output_vrt =   'kalbarri2coralbay_max_flux_1in2500_84pc.vrt'),

        # Max-speed rasters
        max_speed = list(
            rasters = rasters_speed84,
            mask_rasters = mask_rasters_speed84,
            output_dir = './kalbarri2coralbay_max_speed_1in2500_84pc',
            output_vrt =   'kalbarri2coralbay_max_speed_1in2500_84pc.vrt')

    )

}else{
    stop(paste0('unknown input ', raster_data_list))
}

MC_CORES = 48

#
# END INPUTS
#
for(varname in names(rasters_to_process)){

    rasters = rasters_to_process[[varname]]$rasters
    NA_below = rasters_to_process[[varname]]$NA_below # Might be NULL, treated below
    NA_above = rasters_to_process[[varname]]$NA_above # Might be NULL, treated below
    output_dir = rasters_to_process[[varname]]$output_dir
    output_vrt = rasters_to_process[[varname]]$output_vrt

    mask_rasters = rasters_to_process[[varname]]$mask_rasters # Might be NULL, treated below
    if(is.null(mask_rasters)) mask_rasters = rep("", length=length(rasters))
    
    dir.create(output_dir, recursive=TRUE, showWarnings=FALSE)        

    # Function to apply the thresholds and masking
    threshold_and_mask_raster<-function(filename, mask_raster, output_dir, NA_below, NA_above){

        r1 = rast(filename)
        output_file = paste0(output_dir, '/', basename(filename))

        # Clip above or below
        if (!is.null(NA_below)) r1[r1 < NA_below] = NA
        if (!is.null(NA_above)) r1[r1 > NA_above] = NA

        # Mask
        if (mask_raster != ""){
            # Mask r1 where mask_raster is NA
            r2 = is.na(rast(mask_raster))
            r1[r2] = NA
            rm(r2)
        }
        writeRaster(r1, file=output_file, gdal=c('COMPRESS=DEFLATE'), overwrite=TRUE)
        rm(r1); gc()
        return(output_file)
    }

    # Make them all
    parallel_run_output = mcmapply(threshold_and_mask_raster, 
        rasters, mask_rasters, 
        MoreArgs=list(output_dir=output_dir, NA_below=NA_below, NA_above=NA_above), 
        mc.cores=MC_CORES)

    # Make a vrt file
    mydir = getwd()
    setwd(output_dir)
    vrt_command = paste0('gdalbuildvrt -resolution highest ', output_vrt, ' *.tif')
    system(vrt_command)
    setwd(mydir)
}
