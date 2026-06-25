# Assembly and filtering of occurrence data that were extracted from their data sources in the previous script
# The cleaning procedure includes the following steps:
# 1. Aggregate data from different sources
# 3. Ensure that datasets are not overlapping
# 4. Remove suspect records using CoordinateCleaner
# 5. Rasterize on grid
# Cleaning of safeguard data is essentially the same but is included in the next script

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 1: Preparation
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Libraries
library(stringr)
library(data.table)
library(raster)
library(terra)
library(tidyverse)
library(countrycode)
library(CoordinateCleaner)
library(ggplot2)
library(progress)

# Functions
source("/PATH/Scripts/Functions/CD0_DATACLEANING_FUNCTIONS.R")

# Paths
path_species_data <- "D:/GBIF_INVERTEBRATE_RAW/GBIF_extracted_data/"
path_GIS_data <- "/PATH/Data/GIS/"
path_save <- "D:/PostFiltering/GBIF_only/"
path_save_obs <- "D:/PostFiltering/OBSorg_only/"
path_final <- "D:/PostFiltering/Final_Rasters_AllData/"
path_results <- "/PATH/DataCleaning/"

# References
# Grid template
project_grid1k <- raster(paste0(path_GIS_data, "BIOCLIMP_NC/EUR11_1991-2020.tif"))[[1]]
crs(project_grid1k) <- CRS('+init=EPSG:3035')
project_grid_r <- rast(project_grid1k)
values(project_grid_r) <- NA

# EUROSTAT country references
EUROSTAT_Countries_1k <- shapefile(paste0(path_GIS_data, "CountryBorders_EUROSTAT/EUROSTAT_Countries_buffered1k_WGS84_nng.shp"))

# Earthworm taxonomy
earth_tax <- "/PATH/Taxonomy_cor_16_07_24_final.csv"
earth_tax <- read.csv(earth_tax, header = TRUE)

# Group variables
taxo_groups_all <- c("Insecta/Coleoptera/Carabidae",
                     "Insecta/Hymenoptera/Formicidae",
                     "Arachnida/Araneae",
                     "Gastropoda",
                     "Insecta/Odonata",
                     "Insecta/Hymenoptera/Ichneumonoidea",
                     "Insecta/Lepidoptera/Heterocera",
                     "Insecta/Orthoptera",
                     "Collembola",
                     "Clitellata/Crassiclitellata",
                     "Insecta/Lepidoptera/Rhopalocera",
                     "Insecta/Diptera/Syrphidae",
                     "Insecta/Hymenoptera/Anthophila")

taxo_groups_gbif <- taxo_groups_all[!taxo_groups_all %in% c("Clitellata/Crassiclitellata",
                                                            "Insecta/Diptera/Syrphidae",
                                                            "Insecta/Hymenoptera/Anthophila")]

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 2: Cleaning GBIF data for the majority of groups
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Loop by taxonomic group
for (i in 1:length(taxo_groups_gbif)){
  
  # Get files
  group_i <- str_split_1(taxo_groups_gbif[i], "/")[length(str_split_1(taxo_groups_gbif[i], "/"))]
  dir.create(paste0(path_save, group_i))
  dir.create(paste0(path_save, group_i, "/Species_rasters"))
  tables_all <- list.files(paste0(path_species_data, taxo_groups_gbif[i]), 
                           pattern = ".csv", recursive = TRUE, full.names = TRUE)
  
  cat(paste("Starting with:", group_i, "\n"))
  cat("Applying standard filters")
  
  # Apply standard filters  
  # Save outputs
  tables_prec <- list()
  cleaning_report <- list()
  
  # Progress
  prbar <- progress_bar$new(format = "(:spin) [:bar] :percent [Elapsed: :elapsedfull || Remaining: :eta]",
                            total = length(tables_all),
                            complete = "=", incomplete = "-", current = ">", clear = FALSE, width = 100)     
  
  
  for (species in 1:length(tables_all)){
    
    prbar$tick()
    
    # Read
    species_i <- sub(".csv", ".tif", str_split_1(tables_all[species],"/")[length(str_split_1(tables_all[species], "/"))])
    temp <- read.csv(tables_all[species], header = TRUE, encoding = "utf-8")
    
    # Remove gridded datasets from WUR provider
    temp <- temp[which(temp$institutionCode != "WUR-Alterra" |
                         is.na(temp$institutionCode)), ]
    
    # Apply standard filters
    # Filter for precision, coordinates and grid
    filter_result <- suppressWarnings(standard_filters(temp, template_raster = project_grid1k,
                                                       precision = 1000, clean_coords = TRUE, clean_dataset = FALSE, on_grid = TRUE,
                                                       outputs = c("summary", "table_prec", "final_rasters"),
                                                       
                                                       # CoordinateCleaner function arguments
                                                       species = "species", seas_ref = EUROSTAT_Countries_1k,
                                                       tests = c("equal","gbif", "institutions", "zeros", "seas")))
    
    # Retrieve outputs
    tables_prec[[species]] <- filter_result[[1]]
    cleaning_report[[species]] <- filter_result[[3]]
    writeRaster(filter_result[[2]], paste0(path_save, group_i, "/Species_rasters/", species_i),
                overwrite = TRUE)
    
  }  
  
  cat("Now processing output files...\n")
  
  # Create summary dataframe
  cleaning_report_df <- map_df(cleaning_report, ~as.data.frame(t(.)))
  colnames(cleaning_report_df) <- c("Start", "Precision", "CC_coords", "CC_data", "Grid", "End")
  cleaning_report_df$File <- tables_all
  
  # Save
  write.csv(cleaning_report_df, paste0(path_save, group_i, "/", group_i, "_CleaningSummary.csv"), 
            row.names = FALSE)
  
  # Create maps of sampling effort and species richness in Europe
  
  # Combine all filtering tables to a single data.frame
  all_pfiltering <- do.call("rbind", tables_prec)
  
  # Convert to spatial format and reproject to project grid
  all_pfiltering_sp <- vect(all_pfiltering, 
                            geom = c("decimalLongitude", "decimalLatitude"), 
                            crs = "+proj=longlat +datum=WGS84 +no_defs +type=crs", keepgeom = FALSE)
  
  all_pfiltering_sp <- terra::project(all_pfiltering_sp, project_grid_r)
  
  # Sampling effort: count the number of observations by cell
  sampling_effort_filt <- rasterize(all_pfiltering_sp, project_grid_r, field = "species", fun = length, background = NA)
  
  # Species richness: count the number of unique species by cell
  species_richness_filt <- rasterize(all_pfiltering_sp, project_grid_r, field = "species", fun = spec_richness, background = NA)
  
  # Save
  write.csv(all_pfiltering, paste0(path_save, group_i, "/", group_i, "_GroupObs_AfterFilt.csv"),
            row.names = FALSE)
  writeRaster(sampling_effort_filt, paste0(path_save, group_i, "/", group_i, "_SamplingEffort_AfterFilt.tif"))
  writeRaster(species_richness_filt, paste0(path_save, group_i, "/", group_i, "_SpeciesRichness_AfterFilt.tif"))
  
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 3: Cleaning observation org
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Define groups for which we have data
obs_taxo_groups <- taxo_groups_gbif[-which(taxo_groups_gbif %in% c("Collembola", "Clitellata/Crassiclitellata",
                                                                   "Insecta/Orthoptera"))]

# Load observation.org filtered data
obs_org_filtered <- fread("D:/Observations_ORG/Filtered_Dataset_P0/ObservationOrg_Filtered_Data.csv")

# Loop through taxonomic groups
for (i in 1:length(obs_taxo_groups)){
  
  # Get species files
  group_i <- str_split_1(obs_taxo_groups[i], "/")[length(str_split_1(obs_taxo_groups[i], "/"))]
  dir.create(paste0(path_save_obs, group_i))
  dir.create(paste0(path_save_obs, group_i, "/Species_rasters"))
  tables_all <- list.files(paste0(path_species_data, obs_taxo_groups[i]), 
                           pattern = ".csv", recursive = TRUE, full.names = TRUE)
  
  cat(paste("Starting with:", group_i, "\n"))
  cat("Applying standard filters")
  
  # Apply standard filters  
  # Save outputs
  k <- 1
  cleaning_report <- list()
  tables_prec <- list()
  file_name <- c()
  obs_start <- rep(0, length(tables_all))
  is_obscure_at <- rep(0, length(tables_all))
  
  # Progress
  prbar <- progress_bar$new(format = "(:spin) [:bar] :percent [Elapsed: :elapsedfull || Remaining: :eta]",
                            total = length(tables_all),
                            complete = "=", incomplete = "-", current = ">", clear = FALSE, width = 100)     
  
  
  for (species in 1:length(tables_all)){
    
    prbar$tick()
    
    # Read
    temp <- read.csv(tables_all[species], header = TRUE, encoding = "utf-8")
    
    # Keep observation.org records with a precision > 1 km in GBIF (others retained previously)
    temp <- temp[temp$datasetKey == "8a863029-f435-446a-821e-275f4f641165" & temp$coordinateUncertaintyInMeters > 1000, ]
    
    # Skip if no records
    if (!check_rows(temp)){next}
    obs_start[species] <- nrow(temp)
    
    # Match record IDs and retrieve high resolution coordinates and new precision values
    obstemp <- obs_org_filtered[link %in% temp$occurrenceID, c("naam_lat", "latitude", 
                                                               "longitude", "precision", 
                                                               "link", "obscure")]
    is_obscure_at[species] <- obstemp$obscure[1]
    temp <- merge(temp, obstemp, by.x = "occurrenceID", by.y = "link")
    if (!check_rows(temp)){next}
    
    # Apply standard filters
    # Filter for precision, coordinates and grid
    file_name[k] <- tables_all[species]
    filter_result <- suppressWarnings(standard_filters(temp, template_raster = project_grid1k,
                                                       precision = 1000, precision_col = "precision",
                                                       lon = "longitude", lat = "latitude",
                                                       clean_coords = TRUE, clean_dataset = FALSE, on_grid = TRUE,
                                                       outputs = c("summary", "table_prec", "final_rasters"),
                                                       
                                                       # CoordinateCleaner function arguments
                                                       species = "species", seas_ref = EUROSTAT_Countries_1k,
                                                       tests = c("equal","gbif", "institutions", "zeros", "seas")))
    
    # Retrieve outputs
    species_i <- sub("\\.csv", "_OBSORG.tif", 
                     str_split_1(tables_all[species], "/")[length(str_split_1(tables_all[species], "/"))])
    tables_prec[[k]] <- filter_result[[1]]
    cleaning_report[[k]] <- filter_result[[3]]
    writeRaster(filter_result[[2]], paste0(path_save_obs, group_i, "/Species_rasters/", species_i),
                overwrite = TRUE)
    
    k <- k + 1
    
  }  
  
  cat("Now processing output files...\n")
  
  # Create summary dataframe
  cleaning_report_df <- map_df(cleaning_report, ~as.data.frame(t(.)))
  colnames(cleaning_report_df) <- c("Obs_matched", "Precision", "CC_coords", "CC_data", "Grid", "End")
  cleaning_report_df$file_name <- file_name
  obs_report <- data.frame(Start = obs_start, obscure = is_obscure_at, name = tables_all)
  cleaning_report_df <- merge(obs_report, cleaning_report_df, 
                              by.x = "name", by.y= "file_name", all.x = TRUE)
  write.csv(cleaning_report_df, 
            paste0(path_save_obs, group_i, "/", group_i, "_CleaningSummary_OBSORG.csv"), row.names = FALSE)
  
  # Save cleaned observations and sampling effort
  all_pfiltering <- do.call("rbind", tables_prec)
  all_pfiltering_sp <- vect(all_pfiltering, 
                            geom = c("longitude", "latitude"), 
                            crs = "+proj=longlat +datum=WGS84 +no_defs +type=crs", keepgeom = FALSE)
  all_pfiltering_sp <- terra::project(all_pfiltering_sp, project_grid_r)
  sampling_effort_filt <- rasterize(all_pfiltering_sp, project_grid_r, 
                                    field = "species", fun = length, background = NA)
  species_richness_filt <- rasterize(all_pfiltering_sp, project_grid_r, 
                                     field = "species", fun = spec_richness, background = NA)
  write.csv(all_pfiltering, paste0(path_save_obs, group_i, "/", group_i, "_GroupObs_AfterFilt_OBSORG.csv"),
            row.names = FALSE)
  writeRaster(sampling_effort_filt, 
              paste0(path_save_obs, group_i, "/", group_i, "_SamplingEffort_AfterFilt_OBSORG.tif"))
  writeRaster(species_richness_filt, 
              paste0(path_save_obs, group_i, "/", group_i, "_SpeciesRichness_AfterFilt_OBSORG.tif"))
  
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 4: Cleaning earthworm datasets
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Set earthworm datasets
earth_datanames <- c("GBIF_earthworms", "sWorm", "Edaphobase", "Vers2022", "MINOTAUR")

# Set data path
path_earth <- "PATH/EarthwormObservations/"

# File names
earth_dataset_files <- c("GBIF_cleaned.csv", "sWorm_cleaned.csv", "ED_OK_cleaned.csv", 
                         "V2022_cleaned.csv", "MINOTAUR_cleaned.csv")

# Path save
earth_path_export <- "D:/PostFiltering/"

# Clean earthworm datasets
for (d in 1:length(earth_datanames)){
  
  print(earth_datanames[d])
  
  # Create folder to save results
  save_dataset <- paste0(earth_path_export, earth_datanames[d], "/Species_rasters/")
  dir.create(save_dataset, recursive = TRUE)
  
  # Read data file
  earthworm_dataset <- read.csv(paste0(path_earth, earth_dataset_files[d]), header = TRUE)
  
  # Get species
  species_list <- unique(earthworm_dataset$ScientificName)
  
  # Estimate running time
  prbar <- progress_bar$new(format = "(:spin) [:bar] :percent [Elapsed: :elapsedfull || Remaining: :eta]",
                            total = length(species_list),
                            complete = "=", incomplete = "-", current = ">", clear = FALSE, width = 100)  
  
  # Save outputs
  tables_prec <- list()
  cleaning_report <- list()
  
  # Loop through species
  for (species in 1:length(species_list)){
    
    # Keep only species observations
    species_i <- species_list[species]
    species_table <- earthworm_dataset[earthworm_dataset$ScientificName == species_i, ]
    
    # Set tests depending on the dataset
    # The centroid test is sometimes too strict
    # We will use it specifically for datasets for which we filtered precision based on decimal digits
    if (earth_datanames[d] %in% c("sWorm", "MINOTAUR")){
      tests <- c("equal","gbif", "institutions", "zeros", "seas", "centroids")
    } else {
      tests <- c("equal","gbif", "institutions", "zeros", "seas")
    }
    
    # Clean species observations
    filter_result <- suppressWarnings(standard_filters(species_table, 
                                                       template_raster = project_grid1k,
                                                       precision = NULL, clean_coords = TRUE, 
                                                       clean_dataset = FALSE, on_grid = TRUE,
                                                       lon = "Longitude", lat = "Latitude",
                                                       coord_system = "+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs",
                                                       outputs = c("summary", "table_prec", "final_rasters"),
                                                       
                                                       # CoordinateCleaner function arguments
                                                       species = "ScientificName", seas_ref = EUROSTAT_Countries_1k,
                                                       tests = tests))
    
    # Retrieve outputs
    tables_prec[[species]] <- filter_result[[1]]
    cleaning_report[[species]] <- filter_result[[3]]
    writeRaster(filter_result[[2]], paste0(save_dataset, species_i, ".tif"),
                overwrite = TRUE)
    
    # Progress
    prbar$tick()
    
  }
  
  # Create table of remaining observations, sampling effort and species richness rasters
  cat("Now processing output files...\n")
  
  # Create summary dataframe
  cleaning_report_df <- map_df(cleaning_report, ~as.data.frame(t(.)))
  colnames(cleaning_report_df) <- c("Start", "Precision", "CC_coords", "CC_data", "Grid", "End")
  cleaning_report_df$File <- species_list
  
  # Save
  write.csv(cleaning_report_df, paste0(earth_path_export, earth_datanames[d], "/", 
                                       earth_datanames[d], "_Earthworm_CleaningSummary.csv"), 
            row.names = FALSE)
  
  # Combine all filtering tables to a single data.frame
  all_pfiltering <- do.call("rbind", tables_prec)
  
  # Convert to spatial format and reproject to project grid
  all_pfiltering_sp <- vect(all_pfiltering, 
                            geom = c("Longitude", "Latitude"), 
                            crs = "+proj=longlat +datum=WGS84 +no_defs +type=crs", keepgeom = FALSE)
  
  all_pfiltering_sp <- terra::project(all_pfiltering_sp, project_grid_r)
  
  # Sampling effort: count the number of observations by cell
  sampling_effort_filt <- rasterize(all_pfiltering_sp, project_grid_r, field = "ScientificName", 
                                    fun = length, background = NA)
  
  # Species richness: count the number of unique species by cell
  species_richness_filt <- rasterize(all_pfiltering_sp, project_grid_r, field = "ScientificName", 
                                     fun = spec_richness, background = NA)
  
  # Save
  write.csv(all_pfiltering, paste0(earth_path_export, earth_datanames[d], "/", 
                                   earth_datanames[d], "_Earthworm_GroupObs_AfterFilt.csv"),
            row.names = FALSE)
  writeRaster(sampling_effort_filt, paste0(earth_path_export, earth_datanames[d], 
                                           "/", earth_datanames[d], "_SamplingEffort_AfterFilt.tif"), overwrite = TRUE)
  writeRaster(species_richness_filt, paste0(earth_path_export, earth_datanames[d], "/", 
                                            earth_datanames[d], "_SpeciesRichness_AfterFilt.tif"), overwrite = TRUE)
  
  
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 5: Earthworm sampling effort
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Read coordinates of observations after cleaning
clean_data <- list()
for (d in 1:length(earth_datanames)){
  clean_data[[d]] <- read.csv(paste0(earth_path_export, earth_datanames[d], "/", 
                                     earth_datanames[d], "_Earthworm_GroupObs_AfterFilt.csv"),
                              header = TRUE)
  clean_data[[d]] <- clean_data[[d]][ , c("Longitude", "Latitude", "ScientificName", "Date_Final")]
}
clean_data <- do.call("rbind", clean_data)

# Removal of duplicates with cc_dupl
earth_nodupl <- cc_dupl(clean_data,
                        lon = "Longitude", lat = "Latitude",
                        species = "ScientificName", additions = "Date_Final")

earth_nodupl_sp <- vect(earth_nodupl, 
                        geom = c("Longitude", "Latitude"), 
                        crs = "+proj=longlat +datum=WGS84 +no_defs +type=crs", keepgeom = FALSE)

earth_nodupl_sp <- terra::project(earth_nodupl_sp, project_grid_r)

# Sampling effort: count the number of observations by cell
sampling_effort_earth <- rasterize(earth_nodupl_sp, project_grid_r, field = "ScientificName", 
                                   fun = length, background = NA)

# Save sampling effort raster
writeRaster(sampling_effort_earth, paste0(path_final, group_i, "/", group_i, "_SamplingEffort_All.tif"))


# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 6: Cleaning collembola datasets
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Set earthworm datasets
col_datanames <- c("GBIFcol", "GC", "Edaphobase")

# Set data path
path_col <- "/PATH/CollembolaObservations/"

# Path save
col_path_export <- "D:/PostFiltering/"

# Clean collembola datasets
for (d in 1:length(col_datanames)){
  
  print(col_datanames[d])
  
  # Create folder to save results
  save_dataset <- paste0(col_path_export, col_datanames[d], "/Species_rasters/")
  dir.create(save_dataset, recursive = TRUE)
  
  # Read data file
  collembola_dataset <- read.csv(paste0(path_col, col_datanames[d], "_Collembola_cleaned.csv"), header = TRUE)
  
  # Get species
  species_list <- unique(collembola_dataset$ScientificName_Final)
  
  # Estimate running time
  prbar <- progress_bar$new(format = "(:spin) [:bar] :percent [Elapsed: :elapsedfull || Remaining: :eta]",
                            total = length(species_list),
                            complete = "=", incomplete = "-", current = ">", clear = FALSE, width = 100)  
  
  # Save outputs
  tables_prec <- list()
  cleaning_report <- list()
  
  # Loop through species
  for (species in 1:length(species_list)){
    
    # Keep only species observations
    species_i <- species_list[species]
    species_table <- collembola_dataset[collembola_dataset$ScientificName_Final == species_i, ]
    
    # Clean species observations
    filter_result <- suppressWarnings(standard_filters(species_table, 
                                                       template_raster = project_grid1k,
                                                       precision = NULL, clean_coords = TRUE, 
                                                       clean_dataset = FALSE, on_grid = TRUE,
                                                       lon = "Longitude", lat = "Latitude",
                                                       coord_system = "+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs",
                                                       outputs = c("summary", "table_prec", "final_rasters"),
                                                       
                                                       # CoordinateCleaner function arguments
                                                       species = "ScientificName_Final", seas_ref = EUROSTAT_Countries_1k,
                                                       tests = c("equal","gbif", "institutions", "zeros", "seas")))
    
    # Retrieve outputs
    tables_prec[[species]] <- filter_result[[1]]
    cleaning_report[[species]] <- filter_result[[3]]
    writeRaster(filter_result[[2]], paste0(save_dataset, species_i, ".tif"),
                overwrite = TRUE)
    
    # Progress
    prbar$tick()
    
  }
  
  # Create table of remaining observations, sampling effort and species richness rasters
  cat("Now processing output files...\n")
  
  # Create summary dataframe
  cleaning_report_df <- map_df(cleaning_report, ~as.data.frame(t(.)))
  colnames(cleaning_report_df) <- c("Start", "Precision", "CC_coords", "CC_data", "Grid", "End")
  cleaning_report_df$File <- species_list
  
  # Save
  write.csv(cleaning_report_df, paste0(col_path_export, col_datanames[d], "/", 
                                       col_datanames[d], "_Collembola_CleaningSummary.csv"), 
            row.names = FALSE)
  
  # Combine all filtering tables to a single data.frame
  all_pfiltering <- do.call("rbind", tables_prec)
  
  # Convert to spatial format and reproject to project grid
  all_pfiltering_sp <- vect(all_pfiltering, 
                            geom = c("Longitude", "Latitude"), 
                            crs = "+proj=longlat +datum=WGS84 +no_defs +type=crs", keepgeom = FALSE)
  
  all_pfiltering_sp <- terra::project(all_pfiltering_sp, project_grid_r)
  
  # Sampling effort: count the number of observations by cell
  sampling_effort_filt <- rasterize(all_pfiltering_sp, project_grid_r, field = "ScientificName_Final", 
                                    fun = length, background = NA)
  
  # Species richness: count the number of unique species by cell
  species_richness_filt <- rasterize(all_pfiltering_sp, project_grid_r, field = "ScientificName_Final", 
                                     fun = spec_richness, background = NA)
  
  # Save
  write.csv(all_pfiltering, paste0(col_path_export, col_datanames[d], "/", 
                                   col_datanames[d], "_Collembola_GroupObs_AfterFilt.csv"),
            row.names = FALSE)
  writeRaster(sampling_effort_filt, paste0(col_path_export, col_datanames[d], 
                                           "/", col_datanames[d], "_SamplingEffort_AfterFilt.tif"), overwrite = TRUE)
  writeRaster(species_richness_filt, paste0(col_path_export, col_datanames[d], "/", 
                                            col_datanames[d], "_SpeciesRichness_AfterFilt.tif"), overwrite = TRUE)
  
  
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Part 7: Collembola sampling effort
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Read coordinates of observations after cleaning
clean_data <- list()
for (d in 1:length(col_datanames)){
  clean_data[[d]] <- read.csv(paste0(col_path_export, col_datanames[d], "/", 
                                     col_datanames[d], "_Collembola_GroupObs_AfterFilt.csv"),
                              header = TRUE)
  clean_data[[d]] <- clean_data[[d]][ , c("Longitude", "Latitude", "ScientificName_Final", "Date_Final", "Precision")]
}
clean_data <- do.call("rbind", clean_data)

# Removal of duplicates with cc_dupl
col_nodupl <- cc_dupl(clean_data,
                      lon = "Longitude", lat = "Latitude",
                      species = "ScientificName_Final", additions = c("Date_Final", "Precision"))

col_nodupl_sp <- vect(col_nodupl, 
                      geom = c("Longitude", "Latitude"), 
                      crs = "+proj=longlat +datum=WGS84 +no_defs +type=crs", keepgeom = FALSE)

col_nodupl_sp <- terra::project(col_nodupl_sp, project_grid_r)

# Sampling effort: count the number of observations by cell
sampling_effort_col <- rasterize(col_nodupl_sp, project_grid_r, field = "ScientificName_Final", 
                                 fun = length, background = NA)

# Save sampling effort raster
writeRaster(sampling_effort_col, paste0(path_final, group_i, "/", group_i, "_SamplingEffort_All.tif"))
