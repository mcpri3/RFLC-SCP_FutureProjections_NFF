# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 1: Preparation
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Libraries: install packages on the cluster 
library(terra)
library(stringr)
library(raster)
library(xgboost)
library(doParallel)
library(biomod2)
library(ggplot2)
library(MASS)
library(gam)
library(parallel)
library(doSNOW)
library(blockCV)
# .libPaths( c("~/R_libs", .libPaths()) )
todo <- read.delim(here::here('data/derived-data/BatchRun/list-of-species_FitSDMs.txt'), sep = ' ', header = F)
group_i <- 'Coleoptera'

# Functions
source(here::here("R/F2_PASelection_FUNCTIONS.R"))
loadRData <- function(fileName){
  load(fileName)
  get(ls()[ls() != "fileName"])
}

# Environmental Rasters
clim_vars <- rast(here::here('data/raw-data/SIG/EUR11_1991-2020.tif'))
soil_vars <- rast(here::here('data/raw-data/SIG/Soil_Variables_S4.tif'))
LU_vars <- rast(here::here('data/raw-data/SIG/LU_Variables_All.tif'))
all_vars_pr <- rast(list(clim_vars, soil_vars, LU_vars))
fr.ex <- rast(here::here('data/derived-data/LUMM/2020.tif'))
all_vars_pr_fr <- crop(all_vars_pr, fr.ex)

# Coordinate Systems
crs(clim_vars) <- crs(soil_vars) <- crs(LU_vars) <- "EPSG:3035"

# Variables for modeling
S0_vars <- c("gdd5", "scd", "bio4", "bio12", "bio15",
             "cec", "soc", "clay", "silt",
             names(LU_vars))

for (species_i in todo$V8) {
  start_time <- Sys.time()
  
  dset <- sub("_", ".", species_i)
  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # Part 2: Get data
  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  
  # Get species observations
  species_files <- rast(here::here(paste0('data/raw-data/Invertebrates/PostFiltering/Coleoptera/Species_rasters/', species_i, ".tif")))
  species_files <- crop(species_files, clim_vars)
  names(species_files) <- species_i
  
  # Sampling effort
  group_effort <- rast(here::here('data/raw-data/Invertebrates/PostFiltering/Coleoptera/Coleoptera_SamplingEffort_AfterFilt.tif'))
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
  
  # Generate PA with a target weighted strategy
  PA_target_weighted <- custom_background_points(species_occs[ , c("x", "y")], 
                                                 soil_vars[[1]], type = "target",
                                                 nb.background = nPA, nb.fold = nfoldPA,
                                                 obs_effort = group_effort)
  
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
  
  # Prepare rasters
  all_vars_md <- c(clim_vars, soil_vars, LU_vars_int)
  
  # Data formatting
  formatted_data <- BIOMOD_FormatingData(resp.name = sub("_", ".", species_i),
                                         resp.var = PA_target_weighted$resp.var,
                                         expl.var = all_vars_md[[S0_vars]],
                                         dir.name = here::here('data/derived-data/ModelRun/Coleoptera/ModObj/'),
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
  
  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # Part 7: Modeling and Projecting
  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  
  # Modeling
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
  
  # Projections
  sp_BiomodProj <- BIOMOD_Projection(bm.mod = sp_BiomodModelOut,
                                     proj.name = "Current",
                                     new.env = all_vars_pr_fr[[S0_vars]],
                                     models.chosen = "all",
                                     metric.binary = "TSS",
                                     metric.filter = "all",
                                     do.stack = FALSE,
                                     output.format = ".tif")
  
  
  # Choose TSS threshold to filter ensemble
  sm_eval <- sp_BiomodModelOut@models.evaluation@val
  TSS_vals <- sm_eval[which(sm_eval$metric.eval == "TSS"), ]
  TSS_mean <- mean(TSS_vals$validation)
  TSS_sd <- sd(TSS_vals$validation)
  TSS_thres <- TSS_mean - 2*TSS_sd
  
  # Ensemble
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
  
  # Ensemble Projections
  # Model ensemble models
  sp_BiomodEMProj <- BIOMOD_EnsembleForecasting(bm.em = sp_BiomodEM,
                                                bm.proj = sp_BiomodProj,
                                                proj.name = "CurrentEM",
                                                models.chosen = "all",
                                                metric.binary = "TSS",
                                                metric.filter = "all",
                                                do.stack = FALSE,
                                                output.format = ".tif")
  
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
            here::here(paste0("data/derived-data/ModelRun/Coleoptera/EvaluationReports/", species_i, "_evaluations_SM.csv")),
            row.names = FALSE)
  write.csv(em_eval, 
            here::here(paste0("data/derived-data/ModelRun/Coleoptera/EvaluationReports/", species_i, "_evaluations_EM.csv")),
            row.names = FALSE)
  
  
  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # Part 12: Easily accessible current projections
  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # Projection raster
  writeRaster(rast(sp_BiomodEMProj@proj.out@link[1]),
              here::here(paste0("data/derived-data/ModelRun/Coleoptera/Projections/", species_i, "_EMWmean_Raw_Projection.tif")),
              overwrite = TRUE)
  
  writeRaster(rast(sp_BiomodEMProj@proj.out@link[2]),
              here::here(paste0("data/derived-data/ModelRun/Coleoptera/Projections/", species_i, "_EMca_Raw_Projection.tif")),
              overwrite = TRUE)
  
  writeRaster(rast(sp_BiomodEMProj@proj.out@link[3]),
              here::here(paste0("data/derived-data/ModelRun/Coleoptera/Projections/", species_i, "_EMcv_Raw_Projection.tif")),
              overwrite = TRUE)
  
  writeRaster(rast(sp_BiomodEMProj@proj.out@link[6]),
              here::here(paste0("data/derived-data/ModelRun/Coleoptera/Projections/", species_i, "_EMWmean_TSSfilt_Projection.tif")),
              overwrite = TRUE)
  
  writeRaster(rast(sp_BiomodEMProj@proj.out@link[7]),
              here::here(paste0("data/derived-data/ModelRun/Coleoptera/Projections/", species_i, "_EMca_TSSfilt_Projection.tif")),
              overwrite = TRUE)
  
  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # Part 13: Control Maps
  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # Plot using the committee averaging raster
  EM_raster <- rast(sp_BiomodEMProj@proj.out@link[7])
  
  png(here::here(paste0("data/derived-data/ModelRun/Coleoptera/CheckMaps/", species_i, "_CheckPro_CAP.png")), width = 1000, height = 1000)
  plot(EM_raster, main = paste(species_i, "- CA proj + obs"))
  points(species_occs[, 1:2])
  dev.off()
  
  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # Part 14: Report
  # ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  end_time <- Sys.time()
  timerun <- end_time - start_time
  
  report <- data.frame(species = species_i, group = 'Coleoptera', PresencesModel = nprfin,
                       BackgroundPoints = nPA, CVType = typecv, FailedModels = nmodfail,
                       EnsembleModels = nemmod, ThresholdTSS = TSS_thres, Duration = timerun)
  
  write.csv(report, 
            here::here(paste0("data/derived-data/ModelRun/Coleoptera/SummaryReport/", species_i, "_SummaryReport.csv")),
            row.names = FALSE)
}
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# THE END
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
library(biomod2)
# Coleoptera
todo <- read.delim(here::here('data/derived-data/BatchRun/list-of-species_FitSDMs.txt'), sep = ' ', header = F)
fam <- 'Coleoptera'

for (s in todo$V8[-c(8,9)]) { # num8 et 9 done 
  # load model
  path <- here::here(paste0("data/derived-data/ModelRun/", fam, '/ModObj/', gsub('_', '.', s), '/'))
  sp_BiomodModelOut <- get(load(paste0(path, gsub('_', '.', s), '.C1.models.out'))) #all fitted models
  sp_BiomodEM <- get(load(paste0(path, gsub('_', '.', s), '.C1.ensemble.models.out'))) #ensemble model filtered on good models only
  
  # Environmental Rasters
  for (scen in c('GFDL-ESM4_ssp1_nff_culture', 'GFDL-ESM4_ssp1_nff_society', 'GFDL-ESM4_ssp1_nff_nature',
                 'MPI-ESM1-2-HR_ssp1_nff_culture', 'MPI-ESM1-2-HR_ssp1_nff_society', 'MPI-ESM1-2-HR_ssp1_nff_nature',
                 'UKESM1-0-LL_ssp1_nff_culture', 'UKESM1-0-LL_ssp1_nff_society', 'UKESM1-0-LL_ssp1_nff_nature',
                 'GFDL-ESM4_ssp3', 'MPI-ESM1-2-HR_ssp3', 'UKESM1-0-LL_ssp3')) { 
    
    all_vars_pr <- terra::rast(here::here(paste0('data/derived-data/SIG/AllVar_', scen, '.tif')))
    
    sp_BiomodProj <- BIOMOD_Projection(bm.mod = sp_BiomodModelOut, #single model on new env 
                                       proj.name = paste0(scen),
                                       new.env = all_vars_pr, 
                                       models.chosen = "all",
                                       metric.binary = NULL,
                                       metric.filter = NULL,
                                       do.stack = FALSE,
                                       output.format = ".tif",
                                       nb.cpu = parallel::detectCores() - 1)
    
    sp_BiomodEMProj <- BIOMOD_EnsembleForecasting(bm.em = sp_BiomodEM, # Project from the ensemble model 
                                                  bm.proj = sp_BiomodProj,
                                                  proj.name = paste0(scen, 'EM'),
                                                  models.chosen = "all",
                                                  metric.binary = NULL,
                                                  metric.filter = NULL,
                                                  do.stack = FALSE,
                                                  output.format = ".tif",
                                                  nb.cpu = parallel::detectCores() - 1)
  }
}

# Other groups 
todo <- readr::read_csv(here::here("data/raw-data/ShortList-of-fittedSDMs_MT.csv"))
todo$species <- gsub(' ', '_', todo$species)

for (s in todo$species) {
  print(which(s==todo$species)/length(todo$species))
  fam <- todo$family[todo$species == s]
# load model
path <- here::here(paste0("data/derived-data/ModelRun/", gsub('_', '.', s), '/'))
sp_BiomodModelOut <- get(load(paste0(path, gsub('_', '.', s), '.C1.models.out'))) #all fitted models
sp_BiomodModelOut@dir.name <- here::here("data/derived-data/ModelRun/")
sp_BiomodModelOut@link <- here::here(paste0("data/derived-data/ModelRun/", gsub('_', '.', s), '/', gsub('_', '.', s), ".C1.models.out"))
sp_BiomodModelOut@formated.input.data@link <- here::here(paste0("data/derived-data/ModelRun/", gsub('_', '.', s), '/', ".BIOMOD_DATA/C1/formated.input.data"))

sp_BiomodEM <- get(load(paste0(path, gsub('_', '.', s), '.C1.ensemble.models.out'))) #ensemble model filtered on good models only
sp_BiomodEM@dir.name <- here::here("data/derived-data/ModelRun/")
sp_BiomodEM@link <- here::here(paste0("data/derived-data/ModelRun/", gsub('_', '.', s), '/', gsub('_', '.', s), ".C1.ensemble.models.out"))
sp_BiomodEM@models.out@link <- here::here(paste0("data/derived-data/ModelRun/", gsub('_', '.', s), '/', gsub('_', '.', s), ".C1.models.out"))
sp_BiomodEM@models.evaluation@link <- here::here(paste0("data/derived-data/ModelRun/", gsub('_', '.', s), '/', ".BIOMOD_DATA/C1/ensemble.models/models.evaluation"))
sp_BiomodEM@models.prediction@link <- here::here(paste0("data/derived-data/ModelRun/", gsub('_', '.', s), '/', ".BIOMOD_DATA/C1/ensemble.models/models.prediction"))

# Environmental Rasters
for (scen in c('GFDL-ESM4_ssp1_nff_culture', 'GFDL-ESM4_ssp1_nff_society', 'GFDL-ESM4_ssp1_nff_nature',
               'MPI-ESM1-2-HR_ssp1_nff_culture', 'MPI-ESM1-2-HR_ssp1_nff_society', 'MPI-ESM1-2-HR_ssp1_nff_nature',
               'UKESM1-0-LL_ssp1_nff_culture', 'UKESM1-0-LL_ssp1_nff_society', 'UKESM1-0-LL_ssp1_nff_nature',
               'GFDL-ESM4_ssp3', 'MPI-ESM1-2-HR_ssp3', 'UKESM1-0-LL_ssp3')) { 
  
  #check if already done 
  if (!dir.exists(here::here(paste0('data/derived-data/ModelRun/', gsub('_', '.', s), '/proj_', scen, 'EM')))) {
  all_vars_pr <- terra::rast(here::here(paste0('data/derived-data/SIG/AllVar_', scen, '.tif')))
  
  sp_BiomodProj <- BIOMOD_Projection(bm.mod = sp_BiomodModelOut, #single model on new env 
                                       proj.name = paste0(scen),
                                       new.env = all_vars_pr, 
                                       models.chosen = "all",
                                       metric.binary = NULL,
                                       metric.filter = NULL,
                                       do.stack = FALSE,
                                       output.format = ".tif",
                                       nb.cpu = parallel::detectCores() - 1)
  
  sp_BiomodEMProj <- BIOMOD_EnsembleForecasting(bm.em = sp_BiomodEM, # Project from the ensemble model 
                                                bm.proj = sp_BiomodProj,
                                                proj.name = paste0(scen, 'EM'),
                                                models.chosen = "all",
                                                metric.binary = NULL,
                                                metric.filter = NULL,
                                                do.stack = FALSE,
                                                output.format = ".tif",
                                                nb.cpu = parallel::detectCores() - 1)
  } else {
    print('Already done')
  }
}
}
