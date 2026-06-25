#####################################################################################################################
###################################### Prelim. Output folder creation  ##############################################
#####################################################################################################################
# To stock modified maps 
dir.create(here::here('data/derived-data/DistributionMaps/'))
dir.create(here::here('data/derived-data/DistributionMaps/France'))
dir.create(here::here('data/derived-data/DistributionMaps/France/Current')) #copied from RFLC-SCP_FutureProjections
dir.create(here::here('data/derived-data/DistributionMaps/France/Future/'))
dir.create(here::here('data/derived-data/DistributionMaps/France/Future/ssp3_gfdl-esm4'))
dir.create(here::here('data/derived-data/DistributionMaps/France/Future/ssp3_mpi-esm1-2-hr'))
dir.create(here::here('data/derived-data/DistributionMaps/France/Future/ssp3_ukesm1-0-ll'))
dir.create(here::here('data/derived-data/DistributionMaps/France/Future/ssp1_nff_culture_gfdl-esm4'))
dir.create(here::here('data/derived-data/DistributionMaps/France/Future/ssp1_nff_culture_mpi-esm1-2-hr'))
dir.create(here::here('data/derived-data/DistributionMaps/France/Future/ssp1_nff_culture_ukesm1-0-ll'))
dir.create(here::here('data/derived-data/DistributionMaps/France/Future/ssp1_nff_society_gfdl-esm4'))
dir.create(here::here('data/derived-data/DistributionMaps/France/Future/ssp1_nff_society_mpi-esm1-2-hr'))
dir.create(here::here('data/derived-data/DistributionMaps/France/Future/ssp1_nff_society_ukesm1-0-ll'))
dir.create(here::here('data/derived-data/DistributionMaps/France/Future/ssp1_nff_nature_gfdl-esm4'))
dir.create(here::here('data/derived-data/DistributionMaps/France/Future/ssp1_nff_nature_mpi-esm1-2-hr'))
dir.create(here::here('data/derived-data/DistributionMaps/France/Future/ssp1_nff_nature_ukesm1-0-ll'))
dir.create(here::here('data/derived-data/DistributionMaps/France/Masked/'))

##########################################################################################################
###################################### VERTEBRATES #######################################################
##########################################################################################################
##########################################################################
# Crop species maps on France extent + unify names and values between 0/1   
##########################################################################
grid <- sf::st_read(here::here('data/raw-data/Grids/ReferenceGrid_France_bin_1000m.gpkg'))
grid.c <- sf::st_centroid(grid)
rr <- terra::rast(here::here('data/raw-data/Grids/ReferenceGrid_France_bin_1000m.tif'))

myData <- readxl::read_excel("data/raw-data/ListofSpecies.xlsx")
myData <- myData[myData$CLASS %in% c("Amphibia", "Mammalia", "Aves" , "Reptilia"),]
myData$SPECIES_NAME[myData$SPECIES_NAME == 'Phylloscopus sibillatrix'] <- 'Phylloscopus sibilatrix'
myData <- myData[myData$SPECIES_NAME != "Pelophylax grafi",]  
sp.code <- readr::read_csv("data/raw-data/HabitatPreference/nc_vertebrate_list.csv")
sp.code <- sp.code[sp.code$SpeciesName %in% myData$SPECIES_NAME,]

scen <- expand.grid(
  ssp = c('ssp3_ssp3', 'ssp1_nff_culture', 'ssp1_nff_society', 'ssp1_nff_nature'), 
  gcm = c('GFDL-ESM4', 'MPI-ESM1-2-HR', 'UKESM1-0-LL'), 
  sp = sp.code$Code
)
scen$path <- paste0(scen$ssp, '_', scen$gcm, '/', scen$sp, '_ca.tif')
check <- list.files('data/raw-data/DistributionMaps/Future/', recursive = T)
check <- check[grep('_ca.tif', check, fixed = T)]
idx <- !(scen$path %in% check)
scen$path[idx]
scen <- scen[scen$path %in% check,]
scen$outfolder <- paste(scen$ssp, tolower(scen$gcm), sep = '_')
scen$outfolder <- gsub('ssp3_ssp3', 'ssp3', scen$outfolder)

# Parallel backend
cl <- makeCluster(parallel::detectCores() - 1)
registerDoParallel(cl)
# foreach(f = scen$path) %dopar% {
  
  for (f in scen$path) {
    print(f)
  cde <- scen$sp[scen$path == f]
  sp_name <- gsub(' ', '_', sp.code$SpeciesName[sp.code$Code == cde])
  map_path <- here::here(paste0("data/raw-data/DistributionMaps/Future/", f))
  map <- terra::rast(map_path)
  grid.c$val <- terra::extract(map, grid.c)[, 2]
  rr <- terra::rasterize(grid.c, rr, field = "val") / 10000
  out_path <- here::here(paste0("data/derived-data/DistributionMaps/France/Future/", scen$outfolder[scen$path == f], '/', sp_name, '.tif'))
  terra::writeRaster(rr, out_path, overwrite = TRUE)
  }
# stopCluster(cl)

##############################
# Masking SDM with LUMM
##############################
myData <- readxl::read_excel("data/raw-data/ListofSpecies.xlsx")
myData <- myData[myData$CLASS %in% c("Amphibia", "Mammalia", "Aves" , "Reptilia"),]
myData$SPECIES_NAME[myData$SPECIES_NAME == 'Phylloscopus sibillatrix'] <- 'Phylloscopus sibilatrix'
myData <- myData[myData$SPECIES_NAME != "Pelophylax grafi",]  
sp.lst <- gsub(' ', '_', myData$SPECIES_NAME)

pref <- rjson::fromJSON(file = here::here('data/raw-data/HabitatPreference/species_habitat_prefs.json'))
codes.match <- openxlsx::read.xlsx(here::here('data/raw-data/LUMM/LUMM_CodesCorresp.xlsx'))
codes.match <- codes.match[, c('CodeSubclassC', 'CodeF')]
sp.code <- readr::read_csv("data/raw-data/HabitatPreference/nc_vertebrate_list.csv")

scen <- expand.grid(
  ssp = c('ssp3', 'ssp1_nff_culture', 'ssp1_nff_society', 'ssp1_nff_nature'), 
  gcm = c('gfdl-esm4', 'mpi-esm1-2-hr', 'ukesm1-0-ll')
)
scen$lussp = gsub('ssp1_', '', scen$ssp)
scen$folder <- paste(scen$ssp, scen$gcm, sep = '_')

wet <- terra::rast(here::here(paste0('data/raw-data/SIG/hydro/wetlands.tif')))
idx <- is.na(terra::values(wet))
terra::values(wet)[idx] <- 0
riv <- terra::rast(here::here(paste0('data/raw-data/SIG/river_density.tif')))
wet <- terra::crop(wet, terra::ext(3209000, 4285000, 2026000, 3135000))
riv <- terra::crop(riv, terra::ext(3209000, 4285000, 2026000, 3135000))
idx <- terra::values(riv) > 0
riv[idx] <- 1
riv[!idx] <- 0
idx <- na.omit(terra::values(wet)) > 0
wet[idx] <- 1
wet[!idx] <- 0

foreach(f = sp.lst) %dopar% {
  print(f)
  
  # Current
  prob <- terra::rast(here::here(paste0('data/derived-data/DistributionMaps/France/Current/', f, '.tif')))
  lumm <- terra::rast(here::here(paste0('data/derived-data/LUMM/2020.tif')))
  sp.cd <- sp.code$Code[sp.code$SpeciesName %in%  gsub('_', ' ', f)]
  cd.pref <- pref[names(pref) %in% sp.cd][[1]]$lumm
  cd.pref2 <- data.frame(orig.cd = cd.pref)
  cd.pref2 <- dplyr::left_join(cd.pref2, codes.match, by = c('orig.cd' = 'CodeSubclassC'))
  lumm.sp <- lumm
  idx <-  terra::values(lumm.sp) %in% cd.pref2$CodeF
  lumm.sp[idx] <- 1
  lumm.sp[!idx] <- 0
  
  # Add more accurate representation of wetlands and water bodies/rivers 
  if (sum(cd.pref2$CodeF == 3) == 1) { #wetlands 
    lumm.sp <- lumm.sp+wet
    idx <- terra::values(lumm.sp)>0
    lumm.sp[idx] <- 1
    lumm.sp[!idx] <- 0
  }
  
  if (sum(cd.pref2$CodeF == 16) == 1) { #waterbodies & rivers
    lumm.sp <- lumm.sp+riv
    idx <- terra::values(lumm.sp)>0
    lumm.sp[idx] <- 1
    lumm.sp[!idx] <- 0
  }
  
  prob <- prob * lumm.sp
  terra::writeRaster(prob, here::here(paste0('data/derived-data/DistributionMaps/France/Masked/', f, '_2020_NA_NA.tif')), overwrite = T)

  #Future
  for (i in c(1:nrow(scen))) {

    prob <- terra::rast(here::here(paste0('data/derived-data/DistributionMaps/France/Future/', scen$folder[i], '/', f,'.tif')))
    lumm.sp <- terra::rast(here::here(paste0('data/derived-data/LUMM/', scen$lussp[i], '_2050.tif')))
    idx <-  terra::values(lumm.sp) %in% cd.pref2$CodeF
    lumm.sp[idx] <- 1
    lumm.sp[!idx] <- 0
    
    # Add more accurate representation of wetlands and water bodies/rivers 
    if (sum(cd.pref2$CodeF == 3) == 1) { #wetlands 
      lumm.sp <- lumm.sp+wet
      idx <- terra::values(lumm.sp)>0
      lumm.sp[idx] <- 1
      lumm.sp[!idx] <- 0
    }
    
    if (sum(cd.pref2$CodeF == 16) == 1) { #waterbodies & rivers
      lumm.sp <- lumm.sp+riv
      idx <- terra::values(lumm.sp)>0
      lumm.sp[idx] <- 1
      lumm.sp[!idx] <- 0
    }
    
    prob <- prob * lumm.sp
    terra::writeRaster(prob, here::here(paste0('data/derived-data/DistributionMaps/France/Masked/', f, '_2050_', scen$folder[i], '.tif')), overwrite = T)

  }
}

# check <- expand.grid(folder = scen$folder, sp = sp.lst)
# check$file <- paste0("data/derived-data/DistributionMaps/France/Masked/", check$sp, "_2050_", check$folder, '.tif')
# check$file2 <- paste0("data/derived-data/DistributionMaps/France/Masked/", check$sp, "_2020_NA_NA.tif")
# 
# allfiles <- paste0("data/derived-data/DistributionMaps/France/Masked/", list.files("data/derived-data/DistributionMaps/France/Masked/"))
# check$file[!check$file %in% allfiles]
# check$file2[!check$file2 %in% allfiles]
# allfiles[!allfiles %in% unique(c(check$file, check$file2))]
# subfile <- allfiles[grep("2020_", allfiles, fixed = T)]
# subfile <- subfile[-grep("_2020_", subfile, fixed = T)]
# unlink(subfile)


##############################################################################################################################
######################################################## INVERTEBRATES #######################################################
##############################################################################################################################
##########################################################################
# Crop species maps on France extent + unify names and values between 0/1   
##########################################################################
grid <- sf::st_read(here::here('data/raw-data/Grids/ReferenceGrid_France_bin_1000m.gpkg'))
grid.c <- sf::st_centroid(grid)
rr <- terra::rast(here::here('data/raw-data/Grids/ReferenceGrid_France_bin_1000m.tif'))

myData <- readxl::read_excel("data/raw-data/FinalListofSpecies_Insects.xlsx")

# File name homogeneization
files <- list.files('data/raw-data/DistributionMaps/Current/')
for (f in files) {
  new.f <- gsub(' ', '_', f)
  file.rename(here::here(paste0('data/raw-data/DistributionMaps/Current/', f)), here::here(paste0('data/raw-data/DistributionMaps/Current/', new.f)))
}

#Current maps 
for (s in myData$SPECIES_NAME) {
  print(s)
  map <- terra::rast(here::here(paste0('data/raw-data/DistributionMaps/Current/', gsub(' ', '_', s), '_EMca_Raw_Projection.tif')))
  grid.c$val <- terra::extract(map, grid.c)[, 2]
  rr <- terra::rasterize(grid.c, rr, field = "val") / 1000
  out_path <- here::here(paste0("data/derived-data/DistributionMaps/France/Current/", gsub(' ', '_', s), '.tif'))
  terra::writeRaster(rr, out_path, overwrite = TRUE)
}

#Future maps
scen <- expand.grid(
  ssp = c('ssp3_ssp3', 'ssp1_nff_culture', 'ssp1_nff_society', 'ssp1_nff_nature'), 
  gcm = c('GFDL-ESM4', 'MPI-ESM1-2-HR', 'UKESM1-0-LL'), 
  sp = gsub(' ', '_', myData$SPECIES_NAME)
)
scen$path <- paste0(scen$ssp, '_', scen$gcm, '/', scen$sp, '.tif')
scen$outfolder <- paste(scen$ssp, tolower(scen$gcm), sep = '_')
scen$outfolder <- gsub('ssp3_ssp3', 'ssp3', scen$outfolder)

# Parallel backend
cl <- makeCluster(parallel::detectCores() - 1)
registerDoParallel(cl)

for (f in scen$path) {
  sp_name <- scen$sp[scen$path == f]
  map_path <- here::here(paste0("data/raw-data/DistributionMaps/Future/", f))
  map <- terra::rast(map_path)
  grid.c$val <- terra::extract(map, grid.c)[, 2]
  rr <- terra::rasterize(grid.c, rr, field = "val") / 1000
  out_path <- here::here(paste0("data/derived-data/DistributionMaps/France/Future/", scen$outfolder[scen$path == f], '/', sp_name, '.tif'))
  terra::writeRaster(rr, out_path, overwrite = TRUE)
}

##############################
# Masking SDM with LUMM
##############################
# myData <- readxl::read_excel("data/raw-data/FinalListofSpecies_Insects.xlsx")
# hab <- readxl::read_excel("data/raw-data/HabitatPreference/data_esp_hab_REH_invertebres.xlsx")
# sp <- unique(hab$LB_NOM)
# sum(myData$SPECIES_NAME %in% sp)
# myData$SPECIES_NAME[!myData$SPECIES_NAME %in% sp]
# hab <- hab[hab$LB_NOM %in% myData$SPECIES_NAME,]
# hab <- openxlsx::write.xlsx(hab, "data/raw-data/HabitatPreference/data_esp_hab_REH_invertebres_FilteredDoableSp.xlsx")

myData <- readxl::read_excel("data/raw-data/FinalListofSpecies_Insects.xlsx")
sp.lst <- gsub(' ', '_', myData$SPECIES_NAME)

pref <- openxlsx::read.xlsx(here::here('data/raw-data/HabitatPreference/SpHabAssociation_Insects_Formatted.xlsx'))

scen <- expand.grid(
  ssp = c('ssp3', 'ssp1_nff_culture', 'ssp1_nff_society', 'ssp1_nff_nature'), 
  gcm = c('gfdl-esm4', 'mpi-esm1-2-hr', 'ukesm1-0-ll')
)
scen$lussp = gsub('ssp1_', '', scen$ssp)
scen$folder <- paste(scen$ssp, scen$gcm, sep = '_')

wet <- terra::rast(here::here(paste0('data/raw-data/SIG/hydro/wetlands.tif')))
idx <- is.na(terra::values(wet))
terra::values(wet)[idx] <- 0
riv <- terra::rast(here::here(paste0('data/raw-data/SIG/river_density.tif')))
wet <- terra::crop(wet, terra::ext(3209000, 4285000, 2026000, 3135000))
riv <- terra::crop(riv, terra::ext(3209000, 4285000, 2026000, 3135000))
idx <- terra::values(riv) > 0
riv[idx] <- 1
riv[!idx] <- 0
idx <- na.omit(terra::values(wet)) > 0
wet[idx] <- 1
wet[!idx] <- 0

foreach(f = sp.lst) %dopar% {
  print(f)
  
  # Current
  prob <- terra::rast(here::here(paste0('data/derived-data/DistributionMaps/France/Current/', f, '.tif')))
  lumm <- terra::rast(here::here(paste0('data/derived-data/LUMM/2020.tif')))
  
  cd.pref <- pref[pref$Species == gsub('_', ' ', f), -1]
  cd.pref <- as.numeric(colnames(cd.pref)[cd.pref == 1])

  lumm.sp <- lumm
  idx <-  terra::values(lumm.sp) %in% cd.pref
  lumm.sp[idx] <- 1
  lumm.sp[!idx] <- 0
  
  # Add more accurate representation of wetlands and water bodies/rivers 
  if (sum(cd.pref == 3) == 1) { #wetlands 
    lumm.sp <- lumm.sp+wet
    idx <- terra::values(lumm.sp)>0
    lumm.sp[idx] <- 1
    lumm.sp[!idx] <- 0
  }
  
  if (sum(cd.pref == 16) == 1) { #waterbodies & rivers
    lumm.sp <- lumm.sp+riv
    idx <- terra::values(lumm.sp)>0
    lumm.sp[idx] <- 1
    lumm.sp[!idx] <- 0
  }
  
  prob <- prob * lumm.sp
  terra::writeRaster(prob, here::here(paste0('data/derived-data/DistributionMaps/France/Masked/', f, '_2020_NA_NA.tif')), overwrite = T)
  
  #Future
  for (i in c(1:nrow(scen))) {
    
    prob <- terra::rast(here::here(paste0('data/derived-data/DistributionMaps/France/Future/', scen$folder[i], '/', f,'.tif')))
    lumm.sp <- terra::rast(here::here(paste0('data/derived-data/LUMM/', scen$lussp[i], '_2050.tif')))
    
    idx <-  terra::values(lumm.sp) %in% cd.pref
    lumm.sp[idx] <- 1
    lumm.sp[!idx] <- 0
    
    if (sum(cd.pref == 3) == 1) { #wetlands 
      lumm.sp <- lumm.sp+wet
      idx <- terra::values(lumm.sp)>0
      lumm.sp[idx] <- 1
      lumm.sp[!idx] <- 0
    }
    
    if (sum(cd.pref == 16) == 1) { #waterbodies & rivers
      lumm.sp <- lumm.sp+riv
      idx <- terra::values(lumm.sp)>0
      lumm.sp[idx] <- 1
      lumm.sp[!idx] <- 0
    }
    
    prob <- prob * lumm.sp
    terra::writeRaster(prob, here::here(paste0('data/derived-data/DistributionMaps/France/Masked/', f, '_2050_', scen$folder[i], '.tif')), overwrite = T)
    
  }
}
