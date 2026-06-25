#####################################################################################################################
###################################### Prelim. Output folder creation  ##############################################
#####################################################################################################################
# Create the folder of Omniscape parameter files if does not exist 
if (!dir.exists(here::here('data/derived-data/OmniscapeParamFiles/'))) {
  dir.create(here::here('data/derived-data/OmniscapeParamFiles/'))
}
# Create the folder of Omniscape outputs if does not exist 
if (!dir.exists(here::here('data/derived-data/OmniscapeOutput/'))) {
  dir.create(here::here('data/derived-data/OmniscapeOutput/'))
}
# Create the folder of parameter combinations if does not exist 
if (!dir.exists(here::here('data/derived-data/BatchRun/'))) {
  dir.create(here::here('data/derived-data/BatchRun/'))
}
# Create the folder of ecological continuities if does not exist 
if (!dir.exists(here::here('outputs/EcologicalContinuities/'))) {
  dir.create(here::here('outputs/EcologicalContinuities/'))
  dir.create(here::here('outputs/EcologicalContinuities/Raster/'))
  dir.create(here::here('outputs/EcologicalContinuities/Raster/Probs'))
  dir.create(here::here('outputs/EcologicalContinuities/Vector/'))
}

#####################################################################################################################
########################### 1. Generate Omniscape parameter files ###################################################
#####################################################################################################################
# The parameter files are located in the /data/derived-data/OmniscapeParamFiles folder

# Required general dataset 
# Vertebrates 
myData <- readxl::read_excel("data/raw-data/Species-list_withTraits_Vertebrates.xlsx")
myData$SPECIES_NAME_SYNONYM[myData$SPECIES_NAME_SYNONYM == 'Phylloscopus sibillatrix'] <- 'Phylloscopus sibilatrix'
myData <- myData[myData$SPECIES_NAME_SYNONYM != "Pelophylax grafi",]  
myData$SPECIES_NAME_SYNONYM <- gsub(' ', '_', myData$SPECIES_NAME_SYNONYM)

# Insects
myData <- readxl::read_excel(here::here('data/raw-data/FinalListofSpecies_Insects.xlsx'))
myData$SPECIES_NAME <- gsub(' ', '_', myData$SPECIES_NAME)
myData$SPECIES_NAME_SYNONYM <- myData$SPECIES_NAME
# Get DD 
dd <- readxl::read_excel("data/raw-data/DispersalDistanceInsects.xlsx")
dd$SPECIES_NAME_SYNONYM <- gsub(' ', '_', dd$SPECIES_NAME_SYNONYM)
myData <- dplyr::left_join(myData, dd[, c("SPECIES_NAME_SYNONYM", "DISPERSAL_KM")])

# Parameter setting 
p.threshold <- seq(0.5, 0.7, by = 0.2) #suitability threshold 
coef.c <- c(2, 16) #suitability to resistance transformation threshold 
coef.c <- c(0.25, 2) #suitability to resistance transformation threshold 
ssp <- c( 'ssp3', 'ssp1_nff_culture', 'ssp1_nff_society', 'ssp1_nff_nature')
gcm <- c('gfdl-esm4', 'mpi-esm1-2-hr', 'ukesm1-0-ll')
norm.flow <- seq(0.7, 0.9, by = 0.2) #threshold to select pixels from the normalized flow 

all.combi1 <- expand.grid(
  sp = myData$SPECIES_NAME_SYNONYM, 
  TransfoCoef = as.character(coef.c),
  SourceThre = p.threshold, 
  TimePeriod = 2020, 
  SSP = 'NA',
  GCM = 'NA'
)
all.combi2 <- expand.grid(
  sp = myData$SPECIES_NAME_SYNONYM, 
  TransfoCoef = as.character(coef.c),
  SourceThre = p.threshold, 
  TimePeriod = 2050, 
  SSP = ssp,
  GCM = gcm
)
all.combi <- rbind(all.combi1, all.combi2)
dd.db <- myData[, c("SPECIES_NAME_SYNONYM", "DISPERSAL_KM")]
all.combi <- dplyr::left_join(all.combi, dd.db, by = c("sp" = "SPECIES_NAME_SYNONYM"))
colnames(all.combi)[colnames(all.combi) == "DISPERSAL_KM"] <- "DD"
all.combi <- all.combi[, c(1:3, 7, 4:6)]
all.combi$DD <- ifelse(all.combi$DD < 1, round(all.combi$DD, digits = 1), round(all.combi$DD))

path.start <- "/bettik/primam/RFLC-SCP_FutureProjections_NFF" #path to the root folder from which Omniscape algorithm will be run


for (j in 1:nrow(all.combi)) {
  
  transfocoef <- all.combi$TransfoCoef[j]
  dd <- all.combi$DD[j]
  sourcethre <- all.combi$SourceThre[j]
  scen.ssp <- all.combi$SSP[j]
  scen.time <- all.combi$TimePeriod[j]
  scen.gcm <- all.combi$GCM[j]
  sp <- all.combi$sp[j]
  
  config.tplate <- read.table(here::here('data/derived-data/OmniscapeTemplate.ini'))
  config.tplate$V3[config.tplate$V1 == 'solver'] <- "cholmod"
  colnames(config.tplate)[1] <- "param"
  colnames(config.tplate)[3] <- "val"
  
  config.tplate$val[config.tplate$param == "resistance_file"] <- ifelse(dd >= 1, paste0(path.start,"/data/derived-data/ResistanceSurfaces/ResistanceSurface_", 
                                                                                            sp ,  "_TransfoCoef_", transfocoef,'_', scen.time, '_', scen.ssp, '_', scen.gcm, ".tif"), 
                                                                        paste0(path.start,"/data/derived-data/ResistanceSurfaces/100m/ResistanceSurface_", 
                                                                               sp , "_TransfoCoef_", transfocoef, '_', scen.time, '_', scen.ssp, '_', scen.gcm, ".tif"))
  
  config.tplate$val[config.tplate$param == "source_file"] <- ifelse(dd >= 1, paste0(path.start, "/data/derived-data/SourceLayers/SourceLayer_", 
                                                                                        sp , "_SuitThreshold_",sourcethre, '_', scen.time, '_', scen.ssp, '_', scen.gcm, ".tif"), 
                                                                    paste0(path.start, "/data/derived-data/SourceLayers/100m/SourceLayer_", 
                                                                           sp, "_SuitThreshold_",sourcethre , '_', scen.time, '_', scen.ssp, '_', scen.gcm, ".tif"))
  
  config.tplate$val[config.tplate$param == "project_name"] <- paste0(path.start, "/data/derived-data/OmniscapeOutput/OmniscapeOutput_", 
                                                                     sp,  "_TransfoCoef_", transfocoef, "_SuitThreshold_", sourcethre,"_DispDist_", dd, '_', scen.time, '_', scen.ssp, '_', scen.gcm)
  dd.use <- ifelse(dd < 1, dd*1000, dd) #if less than 1km, convert to meters 
  res.pix <- ifelse(dd < 1, 100, 1) #if dd less than 1km, resolution goes to 100meters otherwise stays at 1km
  block.use <- max(1, floor(dd.use/(res.pix*10)))
  config.tplate$val[config.tplate$param == "radius"] <- dd.use/res.pix  #in pixels 
  config.tplate$val[config.tplate$param == "block_size"] <- block.use
  config.tplate <- paste(config.tplate$param, config.tplate$V2, config.tplate$val)
  
  write.table(config.tplate, here::here(paste0("data/derived-data/OmniscapeParamFiles/IniFile_",sp , "_TransfoCoef_", transfocoef,  "_SuitThreshold_", sourcethre,"_DispDist_", dd,"km", 
                                               '_', scen.time, '_', scen.ssp, '_', scen.gcm, ".ini")),
              quote = F, row.names = F, col.names = F)
  
        
}

# Generate the file listing all parameter combination (without the normalized flow), useful for batch running on distance cluster
all.combi$jobID <- c(1:nrow(all.combi))
all.combi <- all.combi[, c("jobID","sp", "TransfoCoef", "SourceThre", "DD", "TimePeriod", "SSP", "GCM")]
all.combi$DD <- as.character(all.combi$DD)
all.combi <- as.matrix(all.combi)
write.table(all.combi, here::here('data/derived-data/BatchRun/list-of-params-for-batchrun-step1-insects.txt'), row.names = F, col.names = F, quote = F)

# Generate the file listing all parameter combination (with the normalized flow), useful for batch running on distance cluster
all.combi1 <- expand.grid(
  sp = myData$SPECIES_NAME_SYNONYM, 
  TransfoCoef = as.character(coef.c),
  SourceThre = p.threshold, 
  TimePeriod = 2020, 
  SSP = 'NA',
  GCM = 'NA', 
  NormFlowThre = norm.flow
)
all.combi2 <- expand.grid(
  sp = myData$SPECIES_NAME_SYNONYM, 
  TransfoCoef = as.character(coef.c),
  SourceThre = p.threshold, 
  TimePeriod = 2050, 
  SSP = ssp,
  GCM = gcm,
  NormFlowThre = norm.flow
)
all.combi.full <- rbind(all.combi1, all.combi2)
all.combi.full <- dplyr::left_join(all.combi.full, dd.db, by = c("sp" = "SPECIES_NAME_SYNONYM"))
colnames(all.combi.full)[colnames(all.combi.full) == "DISPERSAL_KM"] <- "DD"
all.combi.full$DD <- ifelse(all.combi.full$DD < 1, round(all.combi.full$DD, digits = 1), round(all.combi.full$DD))
all.combi.full$jobID <- c(1:nrow(all.combi.full))
all.combi.full <- all.combi.full[, c("jobID","sp", "TransfoCoef", "SourceThre", "DD", "NormFlowThre", "TimePeriod", "SSP", "GCM")]
all.combi.full$DD <- as.character(all.combi.full$DD)
all.combi.full <- as.matrix(all.combi.full)
write.table(all.combi.full, here::here('data/derived-data/BatchRun/list-of-params-for-batchrun-step2-insects.txt'), row.names = F, col.names = F, quote = F)
