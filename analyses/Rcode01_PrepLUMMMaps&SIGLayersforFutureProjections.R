#####################################################################################################################
###################################### Prelim. Output folder creation  ##############################################
#####################################################################################################################
dir.create(here::here('data/derived-data/LUMM/'))

##############################
# Preparing land system maps 
##############################
origin <- terra::rast(here::here('data/raw-data/LUMM/eu_lum_map_12_feb_clip_reclassified.tif'))
grid <- sf::st_read(here::here('data/raw-data/Grids/ReferenceGrid_France_bin_1000m.gpkg'))
grid <- sf::st_transform(grid, sf::st_crs(origin))
origin <- terra::crop(origin, grid)
terra::writeRaster(origin, here::here(paste0('data/derived-data/LUMM/2020.tif')), overwrite = T)

# SSP1
toupdte <- terra::rast(here::here('data/raw-data/LUMM/SSPscenarios/SSP1_East_2050.asc'))
terra::crs(toupdte) <- "epsg:3035"
toupdte.bis <- terra::rast(here::here('data/raw-data/LUMM/SSPscenarios/SSP1_North_2050.asc'))
terra::crs(toupdte.bis) <- "epsg:3035"
toupdte <- terra::merge(toupdte, toupdte.bis)
toupdte.bis <- terra::rast(here::here('data/raw-data/LUMM/SSPscenarios/SSP1_South_2050.asc'))
terra::crs(toupdte.bis) <- "epsg:3035"
toupdte <- terra::merge(toupdte, toupdte.bis)
toupdte.bis <- terra::rast(here::here('data/raw-data/LUMM/SSPscenarios/SSP1_West_2050.asc'))
terra::crs(toupdte.bis) <- "epsg:3035"
toupdte <- terra::merge(toupdte, toupdte.bis)
toupdte <- terra::crop(toupdte, origin)
rast.bin <-  toupdte
terra::values(rast.bin) <- ifelse(is.na(terra::values(rast.bin)), T, F)
toupdte <- terra::ifel(rast.bin, origin, toupdte)
terra::writeRaster(toupdte, here::here('data/derived-data/LUMM/ssp1_2050.tif'), overwrite = T)

# SSP3
toupdte <- terra::rast(here::here('data/raw-data/LUMM/SSPscenarios/SSP3_East_2050.asc'))
terra::crs(toupdte) <- "epsg:3035"
toupdte.bis <- terra::rast(here::here('data/raw-data/LUMM/SSPscenarios/SSP3_North_2050.asc'))
terra::crs(toupdte.bis) <- "epsg:3035"
toupdte <- terra::merge(toupdte, toupdte.bis)
toupdte.bis <- terra::rast(here::here('data/raw-data/LUMM/SSPscenarios/SSP3_South_2050.asc'))
terra::crs(toupdte.bis) <- "epsg:3035"
toupdte <- terra::merge(toupdte, toupdte.bis)
toupdte.bis <- terra::rast(here::here('data/raw-data/LUMM/SSPscenarios/SSP3_West_2050.asc'))
terra::crs(toupdte.bis) <- "epsg:3035"
toupdte <- terra::merge(toupdte, toupdte.bis)
toupdte <- terra::crop(toupdte, origin)
rast.bin <-  toupdte
terra::values(rast.bin) <- ifelse(is.na(terra::values(rast.bin)), T, F)
toupdte <- terra::ifel(rast.bin, origin, toupdte)
terra::writeRaster(toupdte, here::here('data/derived-data/LUMM/ssp3_2050.tif'), overwrite = T)

# NFF: N4N
toupdte <- terra::rast(here::here('data/raw-data/LUMM/NFFscenarios/N4N_yearly_results/East/cov_all.30.asc'))
terra::crs(toupdte) <- "epsg:3035"
toupdte.bis <- terra::rast(here::here('data/raw-data/LUMM/NFFscenarios/N4N_yearly_results/North/cov_all.30.asc'))
terra::crs(toupdte.bis) <- "epsg:3035"
toupdte <- terra::merge(toupdte, toupdte.bis)
toupdte.bis <- terra::rast(here::here('data/raw-data/LUMM/NFFscenarios/N4N_yearly_results/South/cov_all.30.asc'))
terra::crs(toupdte.bis) <- "epsg:3035"
toupdte <- terra::merge(toupdte, toupdte.bis)
toupdte.bis <- terra::rast(here::here('data/raw-data/LUMM/NFFscenarios/N4N_yearly_results/West/cov_all.30.asc'))
terra::crs(toupdte.bis) <- "epsg:3035"
toupdte <- terra::merge(toupdte, toupdte.bis)
toupdte <- terra::crop(toupdte, origin)
rast.bin <-  toupdte
terra::values(rast.bin) <- ifelse(is.na(terra::values(rast.bin)), T, F)
toupdte <- terra::ifel(rast.bin, origin, toupdte)
terra::writeRaster(toupdte, here::here('data/derived-data/LUMM/nff_nature_2050.tif'), overwrite = T)

  
# NFF: N4S
toupdte <- terra::rast(here::here('data/raw-data/LUMM/NFFscenarios/N4S_yearly_results/East/cov_all.30.asc'))
terra::crs(toupdte) <- "epsg:3035"
toupdte.bis <- terra::rast(here::here('data/raw-data/LUMM/NFFscenarios/N4S_yearly_results/North/cov_all.30.asc'))
terra::crs(toupdte.bis) <- "epsg:3035"
toupdte <- terra::merge(toupdte, toupdte.bis)
toupdte.bis <- terra::rast(here::here('data/raw-data/LUMM/NFFscenarios/N4S_yearly_results/South/cov_all.30.asc'))
terra::crs(toupdte.bis) <- "epsg:3035"
toupdte <- terra::merge(toupdte, toupdte.bis)
toupdte.bis <- terra::rast(here::here('data/raw-data/LUMM/NFFscenarios/N4S_yearly_results/West/cov_all.30.asc'))
terra::crs(toupdte.bis) <- "epsg:3035"
toupdte <- terra::merge(toupdte, toupdte.bis)
toupdte <- terra::crop(toupdte, origin)
rast.bin <-  toupdte
terra::values(rast.bin) <- ifelse(is.na(terra::values(rast.bin)), T, F)
toupdte <- terra::ifel(rast.bin, origin, toupdte)
terra::writeRaster(toupdte, here::here('data/derived-data/LUMM/nff_society_2050.tif'), overwrite = T)

# NFF: NasC
toupdte <- terra::rast(here::here('data/raw-data/LUMM/NFFscenarios/NaC_yearly_results/East/cov_all.30.asc'))
terra::crs(toupdte) <- "epsg:3035"
toupdte.bis <- terra::rast(here::here('data/raw-data/LUMM/NFFscenarios/NaC_yearly_results/North/cov_all.30.asc'))
terra::crs(toupdte.bis) <- "epsg:3035"
toupdte <- terra::merge(toupdte, toupdte.bis)
toupdte.bis <- terra::rast(here::here('data/raw-data/LUMM/NFFscenarios/NaC_yearly_results/South/cov_all.30.asc'))
terra::crs(toupdte.bis) <- "epsg:3035"
toupdte <- terra::merge(toupdte, toupdte.bis)
toupdte.bis <- terra::rast(here::here('data/raw-data/LUMM/NFFscenarios/NaC_yearly_results/West/cov_all.30.asc'))
terra::crs(toupdte.bis) <- "epsg:3035"
toupdte <- terra::merge(toupdte, toupdte.bis)
toupdte <- terra::crop(toupdte, origin)
rast.bin <-  toupdte
terra::values(rast.bin) <- ifelse(is.na(terra::values(rast.bin)), T, F)
toupdte <- terra::ifel(rast.bin, origin, toupdte)
terra::writeRaster(toupdte, here::here('data/derived-data/LUMM/nff_culture_2050.tif'), overwrite = T)

######################################################################################################
# Update maps obtained by Sara to integrate wetlands and stack with other variables 
dir.create(here::here('data/derived-data/SIG'))
soil_vars <- terra::rast(paste0("./data/raw-data/SIG/Soil_Variables_S4.tif"))
soil_vars <- terra::subset(soil_vars, c('cec', 'soc', 'clay', 'silt'))

############ NFF CULTURE
LU_vars <- terra::rast(paste0("./data/raw-data/SIG/Future/LU/nff_culture.tif"))
orig <- terra::rast(here::here('data/derived-data/LUMM/nff_culture_2050.tif'))
names(LU_vars) <- tolower(c("ARABLE","BARE_ROCKS","FOREST","GLACIER","GRASSLAND","PERMA_CROP","SETTLEMENT","SHRUB","WATER_BODY","low_intensity","medium_intensity","high_intensity"))
idx <-  terra::values(orig) %in% 3
wetlands <- orig
wetlands[idx] <- 1
wetlands[!idx] <- 0
names(wetlands) <- 'wetlands'
              ################## GCMs ###################
clim_vars <- terra::rast(here::here("./data/raw-data/SIG/Future/Climate/GFDL-ESM4_ssp126_2041-2070.tif"))
clim_vars <- terra::subset(clim_vars, c('gdd5', 'scd', 'bio4', 'bio12', 'bio15'))  
clim_vars <- terra::crop(clim_vars, LU_vars)
soil_vars <- terra::crop(soil_vars, LU_vars)
full <- terra::rast(list(LU_vars, wetlands, clim_vars, soil_vars))
terra::writeRaster(full, here::here('data/derived-data/SIG/AllVar_GFDL-ESM4_ssp1_nff_culture.tif'), overwrite = T)

clim_vars <- terra::rast(here::here("./data/raw-data/SIG/Future/Climate/MPI-ESM1-2-HR_ssp126_2041-2070.tif"))
clim_vars <- terra::subset(clim_vars, c('gdd5', 'scd', 'bio4', 'bio12', 'bio15'))  
clim_vars <- terra::crop(clim_vars, LU_vars)
full <- terra::rast(list(LU_vars, wetlands, clim_vars, soil_vars))
terra::writeRaster(full, here::here('data/derived-data/SIG/AllVar_MPI-ESM1-2-HR_ssp1_nff_culture.tif'), overwrite = T)

clim_vars <- terra::rast(here::here("./data/raw-data/SIG/Future/Climate/UKESM1-0-LL_ssp126_2041-2070.tif"))
clim_vars <- terra::subset(clim_vars, c('gdd5', 'scd', 'bio4', 'bio12', 'bio15'))  
clim_vars <- terra::crop(clim_vars, LU_vars)
full <- terra::rast(list(LU_vars, wetlands, clim_vars, soil_vars))
terra::writeRaster(full, here::here('data/derived-data/SIG/AllVar_UKESM1-0-LL_ssp1_nff_culture.tif'), overwrite = T)

############ NFF SOCIETY
LU_vars <- terra::rast(paste0("./data/raw-data/SIG/Future/LU/nff_society.tif"))
orig <- terra::rast(here::here('data/derived-data/LUMM/nff_society_2050.tif'))
names(LU_vars) <- tolower(c("ARABLE","BARE_ROCKS","FOREST","GLACIER","GRASSLAND","PERMA_CROP","SETTLEMENT","SHRUB","WATER_BODY","low_intensity","medium_intensity","high_intensity"))
idx <-  terra::values(orig) %in% 3
wetlands <- orig
wetlands[idx] <- 1
wetlands[!idx] <- 0
names(wetlands) <- 'wetlands'
                        ################## GCMs ###################
clim_vars <- terra::rast(here::here("./data/raw-data/SIG/Future/Climate/GFDL-ESM4_ssp126_2041-2070.tif"))
clim_vars <- terra::subset(clim_vars, c('gdd5', 'scd', 'bio4', 'bio12', 'bio15'))  
clim_vars <- terra::crop(clim_vars, LU_vars)
full <- terra::rast(list(LU_vars, wetlands, clim_vars, soil_vars))
terra::writeRaster(full, here::here('data/derived-data/SIG/AllVar_GFDL-ESM4_ssp1_nff_society.tif'), overwrite = T)

clim_vars <- terra::rast(here::here("./data/raw-data/SIG/Future/Climate/MPI-ESM1-2-HR_ssp126_2041-2070.tif"))
clim_vars <- terra::subset(clim_vars, c('gdd5', 'scd', 'bio4', 'bio12', 'bio15'))  
clim_vars <- terra::crop(clim_vars, LU_vars)
full <- terra::rast(list(LU_vars, wetlands, clim_vars, soil_vars))
terra::writeRaster(full, here::here('data/derived-data/SIG/AllVar_MPI-ESM1-2-HR_ssp1_nff_society.tif'), overwrite = T)

clim_vars <- terra::rast(here::here("./data/raw-data/SIG/Future/Climate/UKESM1-0-LL_ssp126_2041-2070.tif"))
clim_vars <- terra::subset(clim_vars, c('gdd5', 'scd', 'bio4', 'bio12', 'bio15'))  
clim_vars <- terra::crop(clim_vars, LU_vars)
full <- terra::rast(list(LU_vars, wetlands, clim_vars, soil_vars))
terra::writeRaster(full, here::here('data/derived-data/SIG/AllVar_UKESM1-0-LL_ssp1_nff_society.tif'), overwrite = T)

############ NFF NATURE
LU_vars <- terra::rast(paste0("./data/raw-data/SIG/Future/LU/nff_nature.tif"))
orig <- terra::rast(here::here('data/derived-data/LUMM/nff_nature_2050.tif'))
names(LU_vars) <- tolower(c("ARABLE","BARE_ROCKS","FOREST","GLACIER","GRASSLAND","PERMA_CROP","SETTLEMENT","SHRUB","WATER_BODY","low_intensity","medium_intensity","high_intensity"))
idx <-  terra::values(orig) %in% 3
wetlands <- orig
wetlands[idx] <- 1
wetlands[!idx] <- 0
names(wetlands) <- 'wetlands'
                  ################## GCMs ###################
clim_vars <- terra::rast(here::here("./data/raw-data/SIG/Future/Climate/GFDL-ESM4_ssp126_2041-2070.tif"))
clim_vars <- terra::subset(clim_vars, c('gdd5', 'scd', 'bio4', 'bio12', 'bio15'))  
clim_vars <- terra::crop(clim_vars, LU_vars)
full <- terra::rast(list(LU_vars, wetlands, clim_vars, soil_vars))
terra::writeRaster(full, here::here('data/derived-data/SIG/AllVar_GFDL-ESM4_ssp1_nff_nature.tif'), overwrite = T)

clim_vars <- terra::rast(here::here("./data/raw-data/SIG/Future/Climate/MPI-ESM1-2-HR_ssp126_2041-2070.tif"))
clim_vars <- terra::subset(clim_vars, c('gdd5', 'scd', 'bio4', 'bio12', 'bio15'))  
clim_vars <- terra::crop(clim_vars, LU_vars)
full <- terra::rast(list(LU_vars, wetlands, clim_vars, soil_vars))
terra::writeRaster(full, here::here('data/derived-data/SIG/AllVar_MPI-ESM1-2-HR_ssp1_nff_nature.tif'), overwrite = T)

clim_vars <- terra::rast(here::here("./data/raw-data/SIG/Future/Climate/UKESM1-0-LL_ssp126_2041-2070.tif"))
clim_vars <- terra::subset(clim_vars, c('gdd5', 'scd', 'bio4', 'bio12', 'bio15'))  
clim_vars <- terra::crop(clim_vars, LU_vars)
full <- terra::rast(list(LU_vars, wetlands, clim_vars, soil_vars))
terra::writeRaster(full, here::here('data/derived-data/SIG/AllVar_UKESM1-0-LL_ssp1_nff_nature.tif'), overwrite = T)

############ SSP3
LU_vars <- terra::rast(paste0("./data/raw-data/SIG/Future/LU/ssp3.tif"))
orig <- terra::rast(here::here('data/derived-data/LUMM/ssp3_2050.tif'))
names(LU_vars) <- tolower(c("ARABLE","BARE_ROCKS","FOREST","GLACIER","GRASSLAND","PERMA_CROP","SETTLEMENT","SHRUB","WATER_BODY","low_intensity","medium_intensity","high_intensity"))
idx <-  terra::values(orig) %in% 3
wetlands <- orig
wetlands[idx] <- 1
wetlands[!idx] <- 0
names(wetlands) <- 'wetlands'
                ################## GCMs ###################
clim_vars <- terra::rast(here::here("./data/raw-data/SIG/Future/Climate/GFDL-ESM4_ssp370_2041-2070.tif"))
clim_vars <- terra::subset(clim_vars, c('gdd5', 'scd', 'bio4', 'bio12', 'bio15'))  
clim_vars <- terra::crop(clim_vars, LU_vars)
full <- terra::rast(list(LU_vars, wetlands, clim_vars, soil_vars))
terra::writeRaster(full, here::here('data/derived-data/SIG/AllVar_GFDL-ESM4_ssp3.tif'), overwrite = T)

clim_vars <- terra::rast(here::here("./data/raw-data/SIG/Future/Climate/MPI-ESM1-2-HR_ssp370_2041-2070.tif"))
clim_vars <- terra::subset(clim_vars, c('gdd5', 'scd', 'bio4', 'bio12', 'bio15'))  
clim_vars <- terra::crop(clim_vars, LU_vars)
full <- terra::rast(list(LU_vars, wetlands, clim_vars, soil_vars))
terra::writeRaster(full, here::here('data/derived-data/SIG/AllVar_MPI-ESM1-2-HR_ssp3.tif'), overwrite = T)

clim_vars <- terra::rast(here::here("./data/raw-data/SIG/Future/Climate/UKESM1-0-LL_ssp370_2041-2070.tif"))
clim_vars <- terra::subset(clim_vars, c('gdd5', 'scd', 'bio4', 'bio12', 'bio15'))  
clim_vars <- terra::crop(clim_vars, LU_vars)
full <- terra::rast(list(LU_vars, wetlands, clim_vars, soil_vars))
terra::writeRaster(full, here::here('data/derived-data/SIG/AllVar_UKESM1-0-LL_ssp3.tif'), overwrite = T)
