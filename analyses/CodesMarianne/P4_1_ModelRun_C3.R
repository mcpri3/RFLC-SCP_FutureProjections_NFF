# Modeling script test 1 species, all modeling steps included
# Run on cluster 
# With a successive check point strategy for job resubmission

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 1: Preparation
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Cleaning
rm(list = ls())
gc()
start_time <- Sys.time()

# Libraries
library(stringr)
library(ggplot2)
.libPaths( c("~/R_libs", .libPaths()) )
library(terra)
library(raster)
library(MASS)
library(gam)
library(xgboost)
library(biomod2)
library(parallel)
library(doParallel)
library(treeshap)
library(doSNOW)
library(blockCV)

# Modeling arguments
args <- commandArgs(trailingOnly = TRUE)
group_i <- as.character(args[1])
print(group_i)
species_i <- as.character(args[2])
species_i <- sub("_", " ", species_i)
print(species_i)

# Paths
path_base <- "/bettik/PROJECTS/pr-teembio/tzivanom/"
path_GIS <- paste0(path_base, "Data/GIS/ModelRuns/")
path_occ_r <- paste0(path_base, "Results/Data_Cleaning/Final_Rasters_AllData/")
path_res <- paste0(path_base, "Results/ModelRun/", group_i, "/")
save_shap_all <- paste0(path_res, "SHAP_BPP/", species_i, "/")
save_varimp <- paste0(path_res, "VarImp_BIOMOD/", species_i, "/")

# Functions
source(paste0(path_base, "Scripts/FUNCTIONS/F2_PASelection_FUNCTIONS.R"))
loadRData <- function(fileName){
  load(fileName)
  get(ls()[ls() != "fileName"])
}

# Create new directories if needed
dir.create(paste0(path_res, "EvaluationReports"), recursive = TRUE)
dir.create(paste0(path_res, "VariableContributions"), recursive = TRUE)
dir.create(paste0(path_res, "ResponseCurves"), recursive = TRUE)
dir.create(paste0(path_res, "Projections"), recursive = TRUE)
dir.create(paste0(path_res, "BackgroundPoints"), recursive = TRUE)
dir.create(paste0(path_res, "CheckMaps"), recursive = TRUE)
dir.create(paste0(path_res, "SummaryReport"), recursive = TRUE)
dir.create(paste0(path_res, "OptionFiles"), recursive = TRUE)
dir.create(save_shap_all, recursive = TRUE)
dir.create(save_varimp, recursive = TRUE)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 2: Get data
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Environmental Rasters
clim_vars <- rast(paste0(path_GIS, "EUR11_1991-2020.tif"))
soil_vars <- rast(paste0(path_GIS, "Soil_Variables_S4.tif"))
LU_vars <- rast(paste0(path_GIS, "LU_Variables_All.tif"))
all_vars_pr <- rast(paste0(path_GIS, "Projection_Variables_All.tif"))

# Coordinate Systems
crs(clim_vars) <- crs(soil_vars) <- crs(LU_vars) <- "EPSG:3035"

# Variables for modeling
S0_vars <- c("gdd5", "scd", "bio4", "bio12", "bio15",
             "cec", "soc", "clay", "silt",
             names(LU_vars))

# Get species observations
species_files <- rast(paste0(path_occ_r, group_i, "/Species_rasters/", species_i, ".tif"))
species_files <- crop(species_files, clim_vars)
names(species_files) <- species_i

# Sampling effort
group_effort <- rast(paste0(path_occ_r, group_i, "/", group_i, "_SamplingEffort_All.tif"))
crs(group_effort) <- "EPSG:3035"
group_effort <- crop(group_effort, clim_vars)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 3: Background Points
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
set.seed(24)

# Transform to coordinates
species_occs <- as.data.frame(species_files, xy = TRUE)

# Define number of background points
if (nrow(species_occs) <= 5000){
  nPA <- 10000
} else if (nrow(species_occs) <= 10000){
  nPA <- 20000
} else if (nrow(species_occs) <= 20000){
  nPA <- 30000
} else {
  nPA <- nrow(species_occs)
}

nfoldPA <- 5

# Check point 1. Check if the PAs have already been generated
PA_file <- paste0(path_res, "BackgroundPoints/", group_i, "_", species_i, "_PAs.Rds")
if (file.exists(PA_file)){
  PA_target_weighted <- readRDS(PA_file)
  cat("Found PA file\n")
  
  # If not generate them with a target weighted strategy
} else {
  PA_target_weighted <- custom_background_points(species_occs[ , c("x", "y")], 
                                                 soil_vars[[1]], type = "target",
                                                 nb.background = nPA, nb.fold = nfoldPA,
                                                 obs_effort = group_effort)
  
  # Save PA lists into RDS objects
  saveRDS(PA_target_weighted, file = PA_file)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 4: Prepare Land-Use sub-sampling for intensity and formatting data
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
set.seed(48)
sub_perc <- 0.05

# Get species location coordinates (observations and background points)
species_coordinates <- PA_target_weighted$resp.xy

# Get cells
species_cells <- unique(cellFromXY(LU_vars[[1]], species_coordinates))

# Keep only relevant cells
template_int <- c(LU_vars)
template_int[] <- NA
template_int[species_cells] <- 1
LU_vars_int <- mask(LU_vars, template_int)

# Remove 5% of pixels with information in each LU intensity category (low, medium, high)
int_cats <- c("high_intensity", "low_intensity", "medium_intensity")

for (i in 1:length(int_cats)){
  
  cat(paste("Sub-sampling category:", int_cats[i], "\n"))
  
  # Get pixels in that category
  int_pixels <- which(LU_vars_int[[int_cats[i]]][] == 1)
  
  # Number of pixels to sample
  nbpixels <- floor(length(int_pixels) * sub_perc)
  
  # Sample pixels
  pixels_tomask <- sample(int_pixels, nbpixels, replace = FALSE)
  
  # Remove selected pixels
  LU_vars_int[[int_cats[i]]][pixels_tomask] <- 0
  
}

# Prepare data parameters
dset <- sub(" ", ".", species_i)
dset <- sub("-", ".", dset)
mod_dr <- paste0(path_res, "ModObj/")
dir.create(mod_dr)

# Prepare rasters
all_vars_md <- c(clim_vars, soil_vars, LU_vars_int)

# Data formatting
formatted_data <- BIOMOD_FormatingData(resp.name = dset,
                                       resp.var = PA_target_weighted$resp.var,
                                       expl.var = all_vars_md[[S0_vars]],
                                       dir.name = mod_dr,
                                       resp.xy = PA_target_weighted$resp.xy,
                                       
                                       # Pseudo-absence selection
                                       PA.strategy = "user.defined",
                                       PA.user.table = PA_target_weighted$PA.tab)

nprfin <- length(which(formatted_data@data.species == 1))

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 5: cross-validation folds
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Check the number of observations. If below 50 do random cross-validation
typecv <- "random"

if (nrow(species_occs) < 50){
  
  cv_df <- bm_CrossValidation(bm.format = formatted_data,
                              strategy = "random",
                              nb.rep = 5,
                              perc = 0.75)

#  If over 50 observations use blockCV with spatial cross-validation
  } else {
  
    # Format data to build cross-validation folds
    noccs <- length(which(formatted_data@data.species == 1))
    prep_cv_PA <- list()
    prep_cv_vec <- list()
    prep_cv_na <- numeric(length = nfoldPA)
    
    for (i in 1:nfoldPA){
      
      prep_cv_df <- cbind(formatted_data@coord[which(formatted_data@PA.table[  , i]), ],
                              formatted_data@data.species[which(formatted_data@PA.table[ , i])])
      
      colnames(prep_cv_df)[3] <- "presence"
      prep_cv_df$presence[which(is.na(prep_cv_df$presence))] <- 0
      
      prep_cv_PA[[i]] <- SpatialPointsDataFrame(coords = prep_cv_df[ , c("x", "y")],
                                            proj4string = CRS("EPSG:3035"), data = prep_cv_df)
      prep_cv_vec[[i]] <- prep_cv_df$presence
      prep_cv_na[i] <- length(which(prep_cv_df$presence == 0))
      
    }
    
    # Create cross-validation folds with the block-CV method
    size_vals <- c(100000, 50000, 20000, 10000)
    
    for (i in 1:length(size_vals)){
      
      cat("Now trying size ", size_vals[i], "\n")
      
      cv_PA <- list()
      cv_ok <- logical(length = nfoldPA)
      
      for (k in 1:nfoldPA){
        
        cv_PA[[k]] <- cv_spatial(prep_cv_PA[[k]], column = "presence", k = 5, selection= "random",
                                 iteration = 100, biomod2 = TRUE, plot = FALSE, size = size_vals[i])
        cv_ok[k] <- all(cv_PA[[k]]$records >= 5)
        if (cv_ok[k] == FALSE){ break }
        
      }
      
      # Check that cross-validation folds are okay
      if (all(cv_ok == TRUE)){
        
        # Prepare template matrix
        ncols <- nfoldPA * 5
        nrows <- noccs + sum(prep_cv_na)
        template_mat <- matrix(NA, nrow = nrows, ncol = ncols)
        Run_names <- c()
        
        # Format cross-validation table
        for (k in 1:nfoldPA){
          
          # Get run names
          Run_names <- c(Run_names, paste0(paste0("_PA", k, "_RUN"), seq(1:5)))
          
          # Get cv fold biomod table and split presence and PA assignments
          cv_table <- cv_PA[[k]]$biomod_table
          cv_present <- cv_table[which(prep_cv_vec[[k]] == 1), ]
          cv_absent <- cv_table[which(prep_cv_vec[[k]] == 0), ]
          
          # Get column and row identities for placements
          # Presences
          id_c <- c((k-1)*5 + 1, 5*k)
          id_pr_r <- c(1, noccs)
          
          # PAs
          if (k == 1){
            CL_Before <- 0
          } else {
            CL_Before <- sum(prep_cv_na[1:(k-1)])
          }
          CL_After <- sum(prep_cv_na[1:k])
          id_pa_r <- c(CL_Before + noccs + 1, CL_After + noccs)
          
          # Place presence and PA assignments
          template_mat[id_pr_r[1]:id_pr_r[2] , id_c[1]:id_c[2]] <- cv_present[ , ]
          template_mat[id_pa_r[1]:id_pa_r[2] , id_c[1]:id_c[2]] <- cv_absent[ , ]
          
        }
        
        # Assign matrix colnames
        colnames(template_mat) <- Run_names
        cv_df <- template_mat
        
        # Exit loop
        typecv <- paste0("block_", size_vals[i])
        break
        
        # Check if this is the end of the loop and cross-validation folds still not okay
      } else if (i == length(size_vals)) {
        
        # Random cross-validation if species observations too clustered
        cv_df <- bm_CrossValidation(bm.format = formatted_data,
                                    strategy = "random",
                                    nb.rep = 5,
                                    perc = 0.75)
        
      }
    }
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 6: Tuning
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Check point 2: check if the tuning has been completed
Options_file <- paste0(path_res, "OptionFiles/", group_i, "_", species_i, "_Opt.Rds")
if (file.exists(Options_file)){
  opt.user <- readRDS(Options_file)
  cat("Found user options\n")
  
  # Tuning
} else {
  
  # Specify general modeling options
  allModels <- c('GLM', 'RF', 'XGBOOST', "GAM")
  defaultOptions <- bm_ModelingOptions(data.type = "binary", models = allModels, 
                                       strategy = "bigboss")
  
  # Tune XGBOOST
  tuned.xgb <- bm_Tuning(model = c("XGBOOST"),
                         tuning.fun = c("xgbTree"),
                         do.formula = FALSE,
                         do.stepAIC = FALSE,
                         calib.lines = cv_df,
                         bm.options = defaultOptions@options$XGBOOST.binary.xgboost.xgboost,
                         bm.format = formatted_data,
                         params.train = list(XGBOOST.nrounds = 50, 
                                             XGBOOST.max_depth = seq(1, 3), 
                                             XGBOOST.eta = c(0.1, 0.3, 0.4, 0.5), 
                                             XGBOOST.gamma = 0, 
                                             XGBOOST.colsample_bytree = c(0.6, 0.8), 
                                             XGBOOST.min_child_weight = 1,
                                             XGBOOST.subsample = 0.5))
  
  # Prepare formula for tuning GLM with stepAIC
  prepformula <- paste(names(LU_vars), collapse = "+")
  quadvars <- c("gdd5", "scd", "bio4", "bio12", "cec", "soc", "clay", "silt", "bio15")
  for (i in 1:length(quadvars)){
    var <- paste("I(", quadvars[i], "^2) + ", quadvars[i])
    prepformula <- paste(prepformula, "+", var)
  }
  GLM_form <- as.formula(paste(dset, "~", prepformula))
  
  # Prepare formula for tuning GAM with stepGAM
  term_list <- list()
  # Prepare step formulas
  for (i in 1:length(S0_vars)){
    
    # Add list for the term
    if (S0_vars[i] %in% names(LU_vars_int)){
      # Linear terms for categorical variables
      term_list[[i]] <- as.formula(paste("~ 1 + ", S0_vars[i]))
    } else {
      # Fixed degrees of freedom to 3 for non land-use variables
      term_list[[i]] <- as.formula(paste("~ 1 + gam::s(", S0_vars[i], ", 3)"))
    }
    names(term_list)[i] <- S0_vars[i]
    
  }
  
  # Loop through PA datasets and tune GLM and GAM
  GLM_formulas <- list()
  GAM_formulas <- list()
  for (i in 1:ncol(cv_df)){
    
    cat("Optimizing formulas for CV: ", colnames(cv_df)[i], "\n")
    
    # Format data
    y <- formatted_data@data.species[which(cv_df[ , i] == TRUE)]
    y[which(is.na(y))] <- 0
    x <- formatted_data@data.env.var[which(cv_df[ , i] == TRUE), ]
    data_cv <- cbind(y, x)
    data_cv <- na.omit(data_cv)
    data_cv$y <- as.factor(data_cv$y)
    colnames(data_cv)[1] <- dset
    
    # Get weights
    w1 <- length(which(y == 0))/length(y)
    w0 <- length(which(y == 1))/length(y)
    w <- ifelse(y == 1, w1, w0)
    
    # Create a GLM model
    glmmod <- glm(GLM_form, data = data_cv, weights = w, family = binomial(link = 'logit'))
    
    # Stepwise GLM model selection with BIC
    optform <- stepAIC(glmmod, scope = list(upper = GLM_form, lower = as.formula("dset ~ 1")),
                       direction = "both", trace = 0, k = log(nrow(data_cv)))
    GLM_formulas[[i]] <- optform$formula
    
    # Define "start" gam model object
    gammod_null <- suppressWarnings(gam::gam(as.formula(paste(dset, "~", 1)), data = data_cv, weights = w,
                                             family = binomial(link = 'logit')))
    
    # Stepwise GAM selection
    step_i <- suppressWarnings(step.Gam(gammod_null, scope = term_list, direction = "both", trace = 0))
    
    # Save formula
    GAM_formulas[[i]] <- step_i$formula
    
  }
  
  # Tune sample size in Random Forest to created a downsized Random Forest model
  RF_sampsize <- list()
  for (i in 1:ncol(cv_df)){
    
    y <- formatted_data@data.species[which(cv_df[ , i] == TRUE)]
    size <- length(which(y == 1))
    RF_sampsize[[i]] <- c(size, size)
    
  }
  
  # Format user.defined parameter values
  user.XGBOOST <- list()
  user.RF <- list()
  user.GLM <- list()
  user.GAM <- list()
  
  for (i in 1:ncol(cv_df)){
    
    # XGBOOST parameters
#    xgboostparams <- as.list(tuned.xgb[[i]]$params)
#    user.XGBOOST[[i]] <- xgboostparams[ -1 ]
#    names(user.XGBOOST)[i] <- colnames(cv_df)[i]
    
    # Random Forest parameters
    user.RF[[i]] <- list("sampsize" = RF_sampsize[[i]], mtry = 1)
    names(user.RF)[i] <- colnames(cv_df)[i]
    
    # GLM parameters
    user.GLM[[i]] <- list("formula" = GLM_formulas[[i]])
    names(user.GLM)[i] <- colnames(cv_df)[i]
    
    # GAM parameters
    user.GAM[[i]] <- list("formula" = GAM_formulas[[i]])
    names(user.GAM)[i] <- colnames(cv_df)[i]
    
  }
  
  user.val <- list(GLM.binary.stats.glm = user.GLM,
                   RF.binary.randomForest.randomForest = user.RF,
                   XGBOOST.binary.xgboost.xgboost = tuned.xgb,
                   GAM.binary.gam.gam = user.GAM)
  
  opt.user <- bm_ModelingOptions(data.type = "binary",
                                 models = c("GLM", "RF", "XGBOOST", "GAM.gam.gam"),
                                 strategy = 'user.defined',
                                 user.base = "bigboss",
                                 user.val = user.val,
                                 bm.format = formatted_data, 
                                 calib.lines = cv_df)
  
  # Save file
  saveRDS(opt.user, file = Options_file)
  
}

gc()
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 7: Modeling and Projecting
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# For every step check if the object exists already or not to avoid carrying out extra steps

# Modeling
model_file <- paste0(mod_dr, dset, "/", dset, ".C1.models.out")
if (file.exists(model_file)) {
  sp_BiomodModelOut <- get(load(model_file))
  cat("Found Models\n")
  
} else {
  sp_BiomodModelOut <- BIOMOD_Modeling(bm.format = formatted_data,
                                       modeling.id = "C1",
                                       models = c("GLM", "XGBOOST", "RF", "GAM"),
                                       CV.do.full.models = FALSE,
                                       CV.strategy = "user.defined",
                                       CV.user.table = cv_df,
                                       OPT.data.type = "binary",
                                       OPT.strategy = "user.defined",
                                       OPT.user.base = "bigboss",
                                       OPT.user = opt.user,
                                       metric.eval = c("TSS", "BOYCE"),
                                       seed.val = 123,
                                       nb.cpu = 1)
  
  gc()
}

# Control memory use
terraOptions(todisk = TRUE, memfrac = 0.4)

# Projections
proj_file <- paste0(mod_dr, dset, "/proj_Current/", dset, ".Current.projection.out")
if (file.exists(proj_file)) {
  sp_BiomodProj <- get(load(proj_file))
  cat("Found single model projections\n")
  
} else {
  sp_BiomodProj <- BIOMOD_Projection(bm.mod = sp_BiomodModelOut,
                                           proj.name = "Current",
                                           new.env = all_vars_pr[[S0_vars]],
                                           models.chosen = "all",
                                           metric.binary = "TSS",
                                           metric.filter = "all",
                                           do.stack = FALSE,
                                           output.format = ".tif")
  
  gc()
}


# Choose TSS threshold to filter ensemble
sm_eval <- sp_BiomodModelOut@models.evaluation@val
TSS_vals <- sm_eval[which(sm_eval$metric.eval == "TSS"), ]
TSS_mean <- mean(TSS_vals$validation)
TSS_sd <- sd(TSS_vals$validation)
TSS_thres <- TSS_mean - 2*TSS_sd

# Ensemble
EM_file <- paste0(mod_dr, dset, "/", dset, ".C1.ensemble.models.out")
if (file.exists(EM_file)) {
  sp_BiomodEM <- get(load(EM_file))
  cat("Found ensemble model\n")
  
} else {
  
  # Model ensemble models
  sp_BiomodEM <- BIOMOD_EnsembleModeling(bm.mod = sp_BiomodModelOut,
                                         models.chosen = "all",
                                         em.by = "all",
                                         em.algo = c("EMwmean", "EMca", "EMcv"),
                                         metric.select = c("TSS"),
                                         metric.select.thresh = max(c(0.4, TSS_thres)),
                                         metric.eval = c('TSS'),
                                         # var.import = 3,
                                         EMwmean.decay = 'proportional',
                                         nb.cpu = 1,
                                         seed.val = 123)
}

# Ensemble Projections
EMproj_file <- paste0(mod_dr, dset, "/proj_CurrentEM/", dset, ".CurrentEM.ensemble.projection.out")
if (file.exists(EMproj_file)) {
  sp_BiomodEMProj <- get(load(EMproj_file))
  cat("Found ensemble projection\n")
  
} else {
  
  # Model ensemble models
  sp_BiomodEMProj <- BIOMOD_EnsembleForecasting(bm.em = sp_BiomodEM,
                                                bm.proj = sp_BiomodProj,
                                                proj.name = "CurrentEM",
                                                models.chosen = "all",
                                                metric.binary = "TSS",
                                                metric.filter = "all",
                                                do.stack = FALSE,
                                                output.format = ".tif")
  
  gc()
}

# Report
if (sp_BiomodModelOut@models.failed[1] == "none"){
  nmodfail <- 0
} else {
  nmodfail <- length(sp_BiomodModelOut@models.failed)
}

nemmod <- length(sp_BiomodEM@em.models_kept)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 8: Get Model Evaluations
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Extract model evaluations
sm_eval$species <- rep(species_i, nrow(sm_eval))
em_eval <- sp_BiomodEM@models.evaluation@val
em_eval$species <- rep(species_i, nrow(em_eval))

# Save evaluations
write.csv(sm_eval, 
          paste0(path_res, "EvaluationReports/", species_i, "_evaluations_SM.csv"),
          row.names = FALSE)
write.csv(em_eval, 
          paste0(path_res, "EvaluationReports/", species_i, "_evaluations_EM.csv"),
          row.names = FALSE)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 9: Calculate SHAP variable contributions
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
set.seed(96)
# Get path to ensemble single models
shap_path_in <- paste0(mod_dr, "/", dset, "/models/C1/")

# Get all models to be evaluated
runmodelobjects <- list.files(path = shap_path_in,  pattern = "_RUN",
                              full.names = TRUE, ignore.case = FALSE)
runmodelobjects <- sort(runmodelobjects, decreasing = FALSE)

# Get locations of observations seen by each run
mod_locs <- get_calib_lines(sp_BiomodModelOut)

# Get data
species_data <- get_formal_data(sp_BiomodModelOut)

# Keep only tree-based models
tree_models <- which(grepl("RF", runmodelobjects) | grepl("XGBOOST", runmodelobjects))
runmodelobjects_tr <- runmodelobjects[tree_models]

# Save feature contribution
varimp_shap <- list()
varimp_shap_neg <- list()

# Loop through SHAP models
for (i in 1:length(runmodelobjects_tr)){
  
  # Repr
  set.seed(96)
  
  # Load run data
  cat(paste("Calculating SHAP values for RUN:", runmodelobjects_tr[i], "\n"))
  run_m <- loadRData(runmodelobjects_tr[i])
  run_name <- str_split_1(runmodelobjects_tr[i], "/")[length(str_split_1(runmodelobjects_tr[i], "/"))]
  
  # Check if run has already been done
  file_shap_ind <- paste0(save_shap_all, "SHAP_individual_explanations_BPP_", run_name, ".csv")
  file_shap_int <- paste0(save_shap_all, "SHAP_mean_interactions_BPP_", run_name, ".csv")
  if (file.exists(file_shap_ind) & file.exists(file_shap_int)){
    
    # Read the shap file
    cat("SHAP values already calculated!\n")
    shap_vals <- read.csv(file_shap_ind, header = TRUE)
    shap_vals <- shap_vals[ , -which(colnames(shap_vals) %in% c("X", "x", "y", "status"))]
    
    # Calculate relative variable importance
    varimp_shap[[i]] <- colSums(abs(shap_vals))
    varimp_shap[[i]] <- varimp_shap[[i]]/sum(varimp_shap[[i]])
    
    # Get part of the relative variable importance covered by negative values
    shap_vals_neg <- shap_vals
    shap_vals_neg[shap_vals_neg > 0] <- 0
    varimp_shap_neg[[i]] <- colSums(abs(shap_vals_neg), na.rm = TRUE)
    varimp_shap_neg[[i]] <- varimp_shap_neg[[i]]/sum(colSums(abs(shap_vals)))
    
  } else {
    
    # Load model
    mod <- run_m@model
    
    # Find CV dataset
    cv_name <- str_extract(run_name, "(_PA[1-9]_RUN[1-9])")
    cvid <- which(colnames(mod_locs) == cv_name)
    
    # Load model observations (filter the feature values table with the rows that were used in this run)
    model_data <- species_data@data.env.var[which(mod_locs[ , cvid]), ]
    
    # Get presence locations and coordinates
    status <- species_data@data.species[which(mod_locs[ , cvid])]
    coords <- species_data@coord[which(mod_locs[ , cvid]), ]
    model_data_pr <- model_data[which(status == 1), ]
    coords_pr <- coords[which(status == 1), ]
    model_data_pa <- model_data[-which(status == 1), ]
    coords_pa <- coords[-which(status == 1), ]
    
    # Keep randomly at most 1000 presences to explain up to 1000 cv presences and 5000 for more (to reduce computation time)
    if (nrow(model_data_pr) >= 1000){
      nsample <- 1000
      ind_pr <- sample(nrow(model_data_pr), nsample, replace = FALSE)
      model_data_pr <- model_data_pr[ind_pr, ]
    } else {
      ind_pr <- seq(1, nrow(model_data_pr))
    }
    
    ind_pa <- sample(nrow(model_data_pa), 1000, replace = FALSE)
    model_data_pa <- model_data_pa[ind_pa, ]
    
    # Get coordinates of selected points
    coords_pr <- coords_pr[ind_pr, ]
    coords_pa <- coords_pa[ind_pa, ]
    
    # Paste together
    model_data <- rbind(model_data_pr, model_data_pa)
    coords <- rbind(coords_pr, coords_pa)
    status <- c(rep(1, nrow(model_data_pr)), rep(0, nrow(model_data_pa)))
    
    # Unify model
    if (grepl("RF", runmodelobjects_tr[i])){
      unified_mod <- randomForest.unify(mod, model_data)
    } else if (grepl("XGBOOST", runmodelobjects_tr[i])) {
      unified_mod <- xgboost.unify(mod, model_data)
    }
    
    # Calculate Treeshap with interactions
    shap_val <- treeshap(unified_mod, model_data, interactions = TRUE)
    
    # Write RUN SHAP
    write.csv(cbind(shap_val$shaps, coords, status), paste0(save_shap_all, "SHAP_individual_explanations_BPP_", run_name, ".csv"))
    
    # Calculate relative variable importance
    varimp_shap[[i]] <- colSums(abs(shap_val$shaps))
    varimp_shap[[i]] <- varimp_shap[[i]]/sum(varimp_shap[[i]])
    
    # Get part of the relative variable importance covered by negative values
    shap_vals_neg <- shap_val$shaps
    shap_vals_neg[shap_vals_neg > 0] <- 0
    varimp_shap_neg[[i]] <- colSums(abs(shap_vals_neg), na.rm = TRUE)
    varimp_shap_neg[[i]] <- varimp_shap_neg[[i]]/sum(colSums(abs(shap_val$shaps)))
    
    # Get SHAP interactions
    shap_int <- apply(shap_val$interactions, c(1,2), function(x) mean(abs(x)))
    write.csv(shap_int, paste0(save_shap_all, "SHAP_mean_interactions_BPP_", run_name, ".csv"))
    
  }
  
}

# Paste SHAP values to get SHAP for the ensemble model
varimpshap_df <- do.call("rbind", varimp_shap)
varimpneg_df <- do.call("rbind", varimp_shap_neg)

# Load the ensemble model object
ensemble_model <- list.files(path = shap_path_in,  pattern = "EMwmeanBy",
                             full.names = TRUE, ignore.case = FALSE)
ensemble_model_obj <- loadRData(ensemble_model)

# Get the ensemble penalization scores and sort to match with the runs
pen_scores <- ensemble_model_obj@penalization_scores

# Check if models were excluded for the ensemble building
if (length(pen_scores) < length(runmodelobjects)){
  
  # Find names of excluded models and add a penalization score of 0
  raw_model_names <- unlist(lapply(runmodelobjects, 
                                   FUN= function(x){return(str_split_1(x, "/")[length(str_split_1(x, "/"))])}))
  excluded_mods <- raw_model_names[which(!(raw_model_names %in% names(pen_scores)))]
  val_ex <- rep(0, length(excluded_mods))
  names(val_ex) <- excluded_mods
  pen_scores <- c(pen_scores, val_ex)
  
}

# Sort to match rows in SHAP table
pen_scores <- pen_scores[sort(names(pen_scores), decreasing = FALSE)]
pen_scores_tr <- pen_scores[tree_models]

# Format
varimpshap_df <- as.data.frame(varimpshap_df)
varimpneg_df <- as.data.frame(varimpneg_df)
varimpshap_df$model <- varimpneg_df$model <- runmodelobjects_tr
varimpshap_df$penalization <- varimpneg_df$penalization <- pen_scores_tr

# Write
write.csv(varimpshap_df, 
          paste0(save_shap_all, species_i, "_TreeSHAP_RelVarImp_BPP.csv"),
          row.names = FALSE)
write.csv(varimpneg_df, 
          paste0(save_shap_all, species_i, "_TreeSHAP_NegVarImp_BPP.csv"),
          row.names = FALSE)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 10: Get BIOMOD variation partitioning
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Loop through tree models
for (i in 1:length(runmodelobjects_tr)){
  
  # Load run data
  cat(paste("BIOMOD variable importance for RUN:", runmodelobjects_tr[i], "\n"))
  run_m <- loadRData(runmodelobjects_tr[i])
  run_name <- str_split_1(runmodelobjects_tr[i], "/")[length(str_split_1(runmodelobjects_tr[i], "/"))]
  
  # Assess checkpoint status
  varimpfile <- paste0(save_varimp, species_i, "_", run_name,"_BM_VarImp.csv")
  if (file.exists(varimpfile)){next}
  
  # Find CV dataset
  cv_name <- str_extract(run_name, "(_PA[1-9]_RUN[1-9])")
  cvid <- which(colnames(mod_locs) == cv_name)
  
  # Load model observations (filter the feature values table with the rows that were used in this run)
  model_data <- species_data@data.env.var[which(mod_locs[ , cvid]), ]
  
  # Get BIOMOD variable importance
  varimp_BM <- bm_VariablesImportance(run_m, model_data, nb.rep = 3, seed.val = 345)
  
  # Save new values
  write.csv(varimp_BM, paste0(save_varimp, species_i, "_", run_name,"_BM_VarImp.csv"), row.names = FALSE)
  
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 11: Plot model response curves
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Calculate response curves
rp_curves_sm <- bm_PlotResponseCurves(sp_BiomodModelOut, main = paste(species_i, "Single Models"))
rp_curves_em <- bm_PlotResponseCurves(sp_BiomodEM, main = paste(species_i, "Ensemble"))

# Light plot formatting
rp_plot_sm <- rp_curves_sm$plot + theme(axis.text = element_text(size = 12),
                                        strip.text = element_text(size = 13, face = "bold")) + ylim(0, 1) 
rp_plot_em <- rp_curves_em$plot + theme(axis.text = element_text(size = 12),
                                        strip.text = element_text(size = 13, face = "bold")) + ylim(0, 1)

# Save
png(paste0(path_res, "ResponseCurves/", species_i, "_RespCurves_SM.png"), width = 1000, height = 1500)
rp_plot_sm
dev.off()
png(paste0(path_res, "ResponseCurves/", species_i, "_RespCurves_EM.png"), width = 1000, height = 1000)
rp_plot_em
dev.off()

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 12: Easily accessible current projections
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Projection raster
writeRaster(rast(sp_BiomodEMProj@proj.out@link[1]),
            paste0(path_res, "Projections/", species_i, "_EMWmean_Raw_Projection.tif"),
            overwrite = TRUE)

writeRaster(rast(sp_BiomodEMProj@proj.out@link[2]),
            paste0(path_res, "Projections/", species_i, "_EMca_Raw_Projection.tif"),
            overwrite = TRUE)

writeRaster(rast(sp_BiomodEMProj@proj.out@link[3]),
            paste0(path_res, "Projections/", species_i, "_EMcv_Raw_Projection.tif"),
            overwrite = TRUE)

writeRaster(rast(sp_BiomodEMProj@proj.out@link[6]),
            paste0(path_res, "Projections/", species_i, "_EMWmean_TSSfilt_Projection.tif"),
            overwrite = TRUE)

writeRaster(rast(sp_BiomodEMProj@proj.out@link[7]),
            paste0(path_res, "Projections/", species_i, "_EMca_TSSfilt_Projection.tif"),
            overwrite = TRUE)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 13: Control Maps
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Plot using the committee averaging raster
EM_raster <- rast(sp_BiomodEMProj@proj.out@link[7])

png(paste0(path_res, "CheckMaps/", species_i, "_CheckPro_CAP.png"), width = 1000, height = 1000)
plot(EM_raster, main = paste(species_i, "- CA proj + obs"))
points(species_occs[, 1:2])
dev.off()

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 14: Report
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
end_time <- Sys.time()
timerun <- end_time - start_time

report <- data.frame(species = species_i, group = group_i, PresencesModel = nprfin,
                     BackgroundPoints = nPA, CVType = typecv, FailedModels = nmodfail,
                     EnsembleModels = nemmod, ThresholdTSS = TSS_thres, Duration = timerun)

write.csv(report, 
          paste0(path_res, "SummaryReport/", species_i, "_SummaryReport.csv"),
          row.names = FALSE)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# THE END
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~