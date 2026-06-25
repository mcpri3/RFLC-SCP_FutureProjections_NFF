############################################################################################################################################################
# This script 1. calculates resistance and source rasters 
############################################################################################################################################################

#####################################################################################################################
###################################### Prelim. Output folder creation  ##############################################
#####################################################################################################################
# Create the folder of source layers if does not exist 
if (!dir.exists(here::here('data/derived-data/SourceLayers/'))) {
  dir.create(here::here('data/derived-data/SourceLayers/'))
}
if (!dir.exists(here::here('data/derived-data/SourceLayers/100m'))) {
  dir.create(here::here('data/derived-data/SourceLayers/100m'))
}
# Create the folder of resistance layers data if does not exist 
if (!dir.exists(here::here('data/derived-data/ResistanceSurfaces/'))) {
  dir.create(here::here('data/derived-data/ResistanceSurfaces/'))
}
if (!dir.exists(here::here('data/derived-data/ResistanceSurfaces/100m'))) {
  dir.create(here::here('data/derived-data/ResistanceSurfaces/100m'))
}

# #####################################################################################################################
# ####################### Calculation of resistance and source maps per species : VERTEBRATES #########################
# #####################################################################################################################

# List of species and parameter setup 
myData <- readxl::read_excel("data/raw-data/ListofSpecies.xlsx")
myData <- myData[myData$CLASS %in% c("Amphibia", "Mammalia", "Aves" , "Reptilia"),]
myData$SPECIES_NAME[myData$SPECIES_NAME == 'Phylloscopus sibillatrix'] <- 'Phylloscopus sibilatrix'
myData <- myData[myData$SPECIES_NAME != "Pelophylax grafi",]  

p.threshold <- seq(0.5, 0.7, by = 0.2) #threshold to define source from estimated probabilities of suitability 
coef.c <- c(2, 16) #habitat suitability to resistance transformation coefficient

# Get DD 
dd <- readxl::read_excel("data/raw-data/Species-list_withTraits_Vertebrates.xlsx")
dd$SPECIES_NAME_SYNONYM <- gsub(' ', '_', dd$SPECIES_NAME_SYNONYM)
dd$SPECIES_NAME_SYNONYM[dd$SPECIES_NAME_SYNONYM == 'Phylloscopus_sibillatrix'] <- "Phylloscopus_sibilatrix"

# Define scenario grid
scen <- expand.grid(
  time = 2050, 
  ssp = c( 'ssp3', 'ssp1_nff_culture', 'ssp1_nff_society', 'ssp1_nff_nature'), 
  gcm = c('gfdl-esm4', 'mpi-esm1-2-hr', 'ukesm1-0-ll'),
  sp = gsub(' ', '_', myData$SPECIES_NAME)
)
scen2 <- expand.grid(time = 2020, ssp = 'NA', gcm = 'NA', sp = gsub(' ', '_', myData$SPECIES_NAME))
scen <- rbind(scen, scen2)
scen$file <- paste(scen$sp, scen$time, scen$ssp, scen$gcm, sep = '_')
n <- nrow(scen)

# Create lookup for dispersal
disp_lookup <- setNames(
  dd$DISPERSAL_KM,
  dd$SPECIES_NAME_SYNONYM
)

plan(multisession, workers = 8)
future_lapply(seq_len(n), function(i) {
    
    cat(i, "/", n, "\n")
    
    scen.f <- scen[i, ]
    f <- scen.f$file
    
    hab.suit <- terra::rast(here::here(paste0("data/derived-data/DistributionMaps/France/Masked/", f, ".tif")))
    res <- 100 - 99 * (1 - exp(-coef.c * hab.suit)) /
      (1 - exp(-coef.c))
    names(res) <- paste0("tranfo.coef.", coef.c)
    
    out_res <- here::here(paste0( "data/derived-data/ResistanceSurfaces/",
                                  "ResistanceSurface_", scen.f$sp,
                                  "_TransfoCoef_", coef.c,
                                  "_", scen.f$time,
                                  "_", scen.f$ssp,
                                  "_", scen.f$gcm,
                                  ".tif"))
    
    terra::writeRaster(res, out_res, overwrite = TRUE)
    
    small_disp <- disp_lookup[[scen.f$sp]] < 1
    if (small_disp) {
      out_res100 <- here::here(paste0("data/derived-data/ResistanceSurfaces/100m/",
                                      "ResistanceSurface_", scen.f$sp,
                                      "_TransfoCoef_", coef.c,
                                      "_", scen.f$time,
                                      "_", scen.f$ssp,
                                      "_", scen.f$gcm,
                                      ".tif"))
      
      res100 <- terra::disagg(res[[1]], fact = 10, filename = out_res100[1], overwrite = T)
      res100 <- terra::disagg(res[[2]], fact = 10, filename = out_res100[2], overwrite = T)
    }
    
    for (thre in p.threshold) {
      
      srce <- hab.suit
      srce[srce < thre] <- 0
      
      terra::writeRaster(srce, here::here(
        paste0("data/derived-data/SourceLayers/",
               "SourceLayer_", scen.f$sp,
               "_SuitThreshold_", thre,
               "_", scen.f$time,
               "_", scen.f$ssp,
               "_", scen.f$gcm,
               ".tif")),
        overwrite = TRUE)
      
      if (small_disp) {
        terra::disagg(srce, fact = 10, filename = here::here(paste0("data/derived-data/SourceLayers/100m/",
                                                                    "SourceLayer_", scen.f$sp,
                                                                    "_SuitThreshold_", thre,
                                                                    "_", scen.f$time,
                                                                    "_", scen.f$ssp,
                                                                    "_", scen.f$gcm,
                                                                    ".tif")), overwrite = T)
      }
    }    
    NULL
  },
  future.seed = TRUE
)


# #####################################################################################################################
# ##################### Calculation of resistance and source maps per species : INVERTEBRATES #########################
# #####################################################################################################################

# List of species and parameter setup 
myData <- readxl::read_excel("data/raw-data/FinalListofSpecies_Insects.xlsx")

p.threshold <- seq(0.5, 0.7, by = 0.2) #threshold to define source from estimated probabilities of suitability 
coef.c <- c(0.25, 2) #habitat suitability to resistance transformation coefficient

# Get DD 
dd <- readxl::read_excel("data/raw-data/DispersalDistanceInsects.xlsx")
dd$SPECIES_NAME_SYNONYM <- gsub(' ', '_', dd$SPECIES_NAME_SYNONYM)

# Define scenario grid
scen <- expand.grid(
  time = 2050, 
  ssp = c( 'ssp3', 'ssp1_nff_culture', 'ssp1_nff_society', 'ssp1_nff_nature'), 
  gcm = c('gfdl-esm4', 'mpi-esm1-2-hr', 'ukesm1-0-ll'),
  sp = gsub(' ', '_', myData$SPECIES_NAME)
)
scen2 <- expand.grid(time = 2020, ssp = 'NA', gcm = 'NA', sp = gsub(' ', '_', myData$SPECIES_NAME))
scen <- rbind(scen, scen2)
scen$file <- paste(scen$sp, scen$time, scen$ssp, scen$gcm, sep = '_')
n <- nrow(scen)

# Create lookup for dispersal
disp_lookup <- setNames(
  dd$DISPERSAL_KM,
  dd$SPECIES_NAME_SYNONYM
)

plan(multisession, workers = 8)
# Colletes_impunctatus
future_lapply(seq_len(n), function(i) {
    
    cat(i, "/", n, "\n")
    
    scen.f <- scen[i, ]
    f <- scen.f$file
    
    hab.suit <- terra::rast(here::here(paste0("data/derived-data/DistributionMaps/France/Masked/", f, ".tif")))
    res <- 100 - 99 * (1 - exp(-coef.c * hab.suit)) /
      (1 - exp(-coef.c))
    names(res) <- paste0("tranfo.coef.", coef.c)
    
    out_res <- here::here(paste0( "data/derived-data/ResistanceSurfaces/",
        "ResistanceSurface_", scen.f$sp,
        "_TransfoCoef_", coef.c,
        "_", scen.f$time,
        "_", scen.f$ssp,
        "_", scen.f$gcm,
        ".tif"))
    
    terra::writeRaster(res, out_res, overwrite = TRUE)
    
    small_disp <- disp_lookup[[scen.f$sp]] < 1
    if (small_disp) {
      out_res100 <- here::here(paste0("data/derived-data/ResistanceSurfaces/100m/",
          "ResistanceSurface_", scen.f$sp,
          "_TransfoCoef_", coef.c,
          "_", scen.f$time,
          "_", scen.f$ssp,
          "_", scen.f$gcm,
          ".tif"))
      
      res100 <- terra::disagg(res[[1]], fact = 10, filename = out_res100[1], overwrite = T)
      res100 <- terra::disagg(res[[2]], fact = 10, filename = out_res100[2], overwrite = T)
    }
    
    for (thre in p.threshold) {
      
      srce <- hab.suit
      srce[srce < thre] <- 0
      
      terra::writeRaster(srce, here::here(
          paste0("data/derived-data/SourceLayers/",
            "SourceLayer_", scen.f$sp,
            "_SuitThreshold_", thre,
            "_", scen.f$time,
            "_", scen.f$ssp,
            "_", scen.f$gcm,
            ".tif")),
        overwrite = TRUE)
      
      if (small_disp) {
          terra::disagg(srce, fact = 10, filename = here::here(paste0("data/derived-data/SourceLayers/100m/",
              "SourceLayer_", scen.f$sp,
              "_SuitThreshold_", thre,
              "_", scen.f$time,
              "_", scen.f$ssp,
              "_", scen.f$gcm,
              ".tif")), overwrite = T)
      }
    }    
    NULL
  },
  future.seed = TRUE
)
