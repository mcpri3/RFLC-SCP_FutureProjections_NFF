# Select background points

# Given a set of presence coordinates
# A raster of explanatory variables
# And a raster of group observation effort

# Three strategies for bias correction

# 1. The probability of selecting background points is higher where observation effort is higher (target-group)
# 2. Background points are selected randomly up to a certain distance from presences (disk)
# 3. Background points are selected at a higher probability where observation effort is higher up to a certain distance from presences (target-disk)

# Function for random selection
select_background_random <- function(presence_coords, expl_vars, nb.background){
  
  # Mask for background point selection
  mask_BA <- expl_vars[[1]]
  mask_BA[!is.na(mask_BA)] <- 1
  
  # Find cell numbers at presences
  cell_IDs <- cellFromXY(mask_BA, presence_coords)
  
  # Set presence cells to NA to prevent selection
  mask_BA[cell_IDs] <- NA
  
  # Random selection
  background_points <- spatSample(mask_BA, nb.background, method = "random", replace  = FALSE, na.rm = TRUE,
                                  xy = TRUE)
  
  return(background_points)
  
}

# Function for target-group selection
select_background_target <- function(presence_coords, expl_vars, nb.background, obs_effort){
  
  # Mask for background point selection
  mask_BA <- expl_vars[[1]]
  mask_BA[!is.na(mask_BA)] <- 1
  
  # Add 1 to sampling effort to have a probability of sampling cells without observations
  obs_effort <- subst(obs_effort, from = NA, to = 0)
  obs_effort <- obs_effort + 1
  
  # Fill weight values from observation effort
  mask_BA <- cover(mask_BA, obs_effort, value = 1)
  
  # Find cell numbers at presences
  cell_IDs <- cellFromXY(mask_BA, presence_coords)
  
  # Set presence cells to NA to prevent selection
  mask_BA[cell_IDs] <- NA
  
  # Random selection
  background_points <- spatSample(mask_BA, nb.background, method = "weights", replace  = FALSE, na.rm = TRUE,
                                  xy = TRUE)
  
  return(background_points)
  
}

# Function for disk selection
select_background_disk <- function(presence_coords, expl_vars, nb.background, dist_max){
  
  # Mask for distance calculations
  mask_BA <- expl_vars[[1]]
  mask_BA[!is.na(mask_BA)] <- NA
  
  # Calcullate distance to presence cells
  cell_IDs <- cellFromXY(mask_BA, presence_coords)
  mask_BA[cell_IDs] <- 1
  mask_BA <- distance(mask_BA, unit = "m", target = NA)
  
  # Filter by maximum distance
  mask_BA[mask_BA > dist_max] <- NA
  mask_BA[mask_BA <= dist_max] <- 1
  
  # Mask by environmental NAs
  mask_BA <- mask(mask_BA, expl_vars[[1]])
  
  # Add NAs for presences
  mask_BA[cell_IDs] <- NA
  
  # Random selection
  background_points <- spatSample(mask_BA, nb.background, method = "random", replace  = FALSE, na.rm = TRUE,
                                  xy = TRUE)
  
  return(background_points)
  
}

# Function for disk + target group selection
select_background_disk_target <- function(presence_coords, expl_vars, nb.background, dist_max, obs_effort){
  
  # Mask for distance calculations
  mask_BA <- expl_vars[[1]]
  mask_BA[!is.na(mask_BA)] <- NA
  
  # Calcullate distance to presence cells
  cell_IDs <- cellFromXY(mask_BA, presence_coords)
  mask_BA[cell_IDs] <- 1
  mask_BA <- distance(mask_BA, unit = "m", target = NA)
  
  # Filter by maximum distance
  mask_BA[mask_BA > dist_max] <- NA
  mask_BA[mask_BA <= dist_max] <- 1
  
  # Mask by environmental NAs
  mask_BA <- mask(mask_BA, expl_vars[[1]])
  
  # Add 1 to sampling effort to have a probability of sampling cells without observations
  obs_effort <- subst(obs_effort, from = NA, to = 0)
  obs_effort <- obs_effort + 1
  
  # Fill weight values from observation effort
  mask_BA <- cover(mask_BA, obs_effort, value = 1)
  
  # Add NAs for presences
  mask_BA[cell_IDs] <- NA
  
  # Random selection
  background_points <- spatSample(mask_BA, nb.background, method = "weights", replace  = FALSE, na.rm = TRUE,
                                  xy = TRUE)
  
  return(background_points)
  
}

# Wrapper + formatting function
custom_background_points <- function(presence_coords, expl_vars, type = "random",
                                     nb.background, nb.fold = 1,
                                     dist_max = NULL, obs_effort = NULL){
  
  cat(paste("Pseudo-absence selection method:", type, "\n"))
  
  # Saving results
  resp_coords <- list()
  resp_vect <- rep(NA, nrow(presence_coords) + nb.background * nb.fold)
  Pa_table <- list()
  
  resp_coords[[1]] <- presence_coords
  resp_vect[1:nrow(presence_coords)] <- 1
  Pa_table[[1]] <- as.data.frame(matrix(TRUE, ncol = nb.fold, nrow = nrow(presence_coords)))
  
  # Loop through PA folds
  for (i in 1:nb.fold){
    
    cat(paste("Getting PA set:", i, "\n"))
    
    # Get fold background points based on type
    if (type == "random"){
      background_points <- select_background_random(presence_coords, expl_vars, nb.background = nb.background)
    } else if (type == "target"){
      background_points <- select_background_target(presence_coords, expl_vars, nb.background = nb.background,
                                                    obs_effort = obs_effort)
    } else if (type == "disk"){
      background_points <- select_background_disk(presence_coords, expl_vars, nb.background = nb.background,
                                                    dist_max = dist_max)
    } else if (type == "target-disk"){
      background_points <- select_background_disk_target(presence_coords, expl_vars, nb.background = nb.background,
                                                    dist_max = dist_max, obs_effort = obs_effort)
    }
    
    # Save
    resp_coords[[i + 1]] <- background_points[ , c("x", "y")]
    Pa_table[[i + 1]] <- as.data.frame(matrix(FALSE, ncol = nb.fold, nrow = nb.background))
    Pa_table[[i + 1]][ , i] <- TRUE
    
  }
  
  # Combine outputs
  resp_coords <- do.call("rbind", resp_coords)
  Pa_table <- do.call("rbind", Pa_table)
  colnames(Pa_table) <- paste0("PA", seq(1, nb.fold))
  
  # Return
  return(list(resp.xy = resp_coords, resp.var = resp_vect, PA.tab = Pa_table))
  
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Adapt ecospat.boyce function to be more forgiving towards presences in NA spots

ecospat.boyce.antina <- function (fit, obs, nclass = 0, window.w = "default", res = 100, 
                                  PEplot = TRUE, rm.duplicate = TRUE, method = "spearman") 
{
  boycei <- function(interval, obs, fit) {
    pi <- sum(as.numeric(obs >= interval[1] & obs <= interval[2]))/length(obs)
    ei <- sum(as.numeric(fit >= interval[1] & fit <= interval[2]))/length(fit)
    return(round(pi/ei, 10))
  }
  if (inherits(fit, "RasterLayer")) {
    if (is.data.frame(obs) || is.matrix(obs)) {
      
      # MODIFIED FROM ORIGINAL: obs <- extract(fit, obs)
      obs <- na.omit(extract(fit, obs))
    }
    fit <- getValues(fit)
    fit <- fit[!is.na(fit)]
  }
  mini <- min(fit, obs)
  maxi <- max(fit, obs)
  if (length(nclass) == 1) {
    if (nclass == 0) {
      if (window.w == "default") {
        window.w <- (max(fit) - min(fit))/10
      }
      vec.mov <- seq(from = mini, to = maxi - window.w, 
                     by = (maxi - mini - window.w)/res)
      vec.mov[res + 1] <- vec.mov[res + 1] + 1
      interval <- cbind(vec.mov, vec.mov + window.w)
    }
    else {
      vec.mov <- seq(from = mini, to = maxi, by = (maxi - 
                                                     mini)/nclass)
      interval <- cbind(vec.mov, c(vec.mov[-1], maxi))
    }
  }
  else {
    vec.mov <- c(mini, sort(nclass[!nclass > maxi | nclass < 
                                     mini]))
    interval <- cbind(vec.mov, c(vec.mov[-1], maxi))
  }
  f <- apply(interval, 1, boycei, obs, fit)
  to.keep <- which(f != "NaN")
  f <- f[to.keep]
  if (length(f) < 2) {
    b <- NA
  }
  else {
    r <- 1:length(f)
    if (rm.duplicate == TRUE) {
      r <- c(1:length(f))[f != c(f[-1], TRUE)]
    }
    b <- cor(f[r], vec.mov[to.keep][r], method = method)
  }
  HS <- apply(interval, 1, sum)/2
  if (length(nclass) == 1 & nclass == 0) {
    HS[length(HS)] <- HS[length(HS)] - 1
  }
  HS <- HS[to.keep]
  if (PEplot == TRUE) {
    plot(HS, f, xlab = "Habitat suitability", ylab = "Predicted/Expected ratio", 
         col = "grey", cex = 0.75)
    points(HS[r], f[r], pch = 19, cex = 0.75)
  }
  return(list(F.ratio = f, cor = round(b, 3), HS = HS))
}
