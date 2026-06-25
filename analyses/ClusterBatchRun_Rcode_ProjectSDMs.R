# Set working directory
setwd('/bettik/primam/RFLC-SCP_FutureProjections_NFF')
library(biomod2, lib.loc = '../local_lib')

# Species and family  
args <- commandArgs(trailingOnly=TRUE) ## get parameters
s <- as.character(args[1]) 
fam <- as.character(args[2]) 

# load model
path <- paste0("/bettik/PROJECTS/pr-teembio/tzivanom/Results/ModelRun/", fam, '/ModObj/', gsub('_', '.', s), '/')
sp_BiomodModelOut <- get(load(paste0(path, gsub('_', '.', s), '.C1.models.out'))) #all fitted models
sp_BiomodEM <- get(load(paste0(path, gsub('_', '.', s), '.C1.ensemble.models.out'))) #ensemble model filtered on good models only

# Environmental Rasters
for (scen in c('nff_culture', 'nff_society', 'nff_nature', 'ssp3')) { 
  
all_vars_pr <- terra::rast(here::here(paste0('data/derived-data/LUMM/AllVarforInsectProjections_', scen, '.tif')))

sp_BiomodProj <- - BIOMOD_Projection(bm.mod = sp_BiomodModelOut, #single model on new env 
                                     proj.name = paste0(scen),
                                     new.env = all_vars_pr, 
                                     models.chosen = "all",
                                     metric.binary = "TSS",
                                     metric.filter = "all",
                                     do.stack = FALSE,
                                     output.format = ".tif")

sp_BiomodEMProj <- BIOMOD_EnsembleForecasting(bm.em = sp_BiomodEM, # Project from the ensemble model 
                                              bm.proj = sp_BiomodProj,
                                              proj.name = paste0(scen, 'EM'),
                                              models.chosen = "all",
                                              metric.binary = "TSS",
                                              metric.filter = "all",
                                              do.stack = FALSE,
                                              output.format = ".tif")
}