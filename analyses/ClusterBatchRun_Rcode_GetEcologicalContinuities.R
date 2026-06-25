#####################################################################################################################
######################## 3. Delineate ecological continuities from Omniscape outputs ################################
#####################################################################################################################
# The delineation of ecological continuities are located in the /outputs/EcologicalContinuities/ folder
setwd('/bettik/primam/RFLC-SCP_FutureProjections_NFF')

args <- commandArgs(trailingOnly=TRUE) ## get parameters
sp <- as.character(args[1]) 
transfo.r <- as.numeric(args[2]) 
suit.p <- as.numeric(args[3]) 
dd <- as.numeric(args[4]) 
time <- as.character(args[5])
ssp <- as.character(args[6])
gcm <- as.character(args[7])

flow.pot <- terra::rast(here::here(paste0('data/derived-data/OmniscapeOutput/OmniscapeOutput_', sp, '_TransfoCoef_', transfo.r,
                                            '_SuitThreshold_', suit.p, '_DispDist_', dd, '_', time, '_', ssp, '_', gcm, '/flow_potential.tif')))

# Double thresholding to identify EC delineation 
vals <- na.omit(terra::values(flow.pot))
vals <- vals[vals!= 0]
vals <- quantile(vals, probs = 0.05)
idx <- terra::values(flow.pot) < vals

fnorm <- seq(0.7, 0.9, by = 0.2)

for (f in fnorm) {

  norm.map <- terra::rast(here::here(paste0('data/derived-data/OmniscapeOutput/OmniscapeOutput_', sp, '_TransfoCoef_', transfo.r,
                                              '_SuitThreshold_', suit.p, '_DispDist_', dd, '_', time, '_', ssp, '_', gcm, '/normalized_cum_currmap.tif')))
  
  
  norm.map[idx] <- 0
  norm.map[norm.map < f] <- 0 
  norm.map[norm.map >= f] <- 1 
  
  # Polygon disaggregation and saving (shapefile and raster formats)
  poly <- terra::as.polygons(norm.map, dissolve = T)
  poly <- poly[poly$normalized_cum_currmap == 1]
  poly <- terra::disagg(poly)
  
  if (length(poly) > 0) {
    
    poly$corridorID <- c(1:length(poly))
    
    terra::writeVector(poly, here::here(paste0('outputs/EcologicalContinuities/Vector/EcologicalContinuities_', sp, '_TransfoCoef_', transfo.r,
                                                 '_SuitThreshold_', suit.p, '_DispDist_', dd, 'km_NormFlowThreshold_', f, '_', time, '_', ssp, '_', gcm, '.gpkg')), filetype = 'GPKG', overwrite = T)
    
    if (terra::res(norm.map)[1] != 1000) {
      norm.map <- terra::aggregate(norm.map, fact = 10, fun = 'mean')
    }
    
    terra::writeRaster(norm.map, here::here(paste0('outputs/EcologicalContinuities/Raster/EcologicalContinuities_', sp, '_TransfoCoef_', transfo.r,
                                                     '_SuitThreshold_', suit.p, '_DispDist_', dd, 'km_NormFlowThreshold_', f, '_', time, '_', ssp, '_', gcm, '.tif')), overwrite = T)
      
    }
  }
