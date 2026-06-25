library(rgbif)
library(stringr)
library(data.table)
library(raster)
library(terra)
library(tidyverse)
library(countrycode)
library(CoordinateCleaner)
library(ggplot2)
library(progress)

#######################################################################################
### READ SPECIES LIST + DOWNLOAD GBIF DATA (MANUALLY) + SPLIT INTO SEPARATE FILES #####
#######################################################################################
myData <- readxl::read_excel("data/raw-data/ListofSpecies.xlsx")
myData <- myData[myData$CLASS == 'Insecta',]
todo <- myData[myData$ORDER == 'Coleoptera',]
keys <- data.frame()
for (s in todo$SPECIES_NAME){
  cde <- name_backbone(s)$usageKey
  keys <- rbind(keys, data.frame(SPECIES_NAME = s, TAXON_KEY = cde)) 
}

# Data cleaning 
occ <- data.table::fread("data/raw-data/Invertebrates/GBIF_DL/Coleoptera/Full_GBIF_DOWNLOAD/occurrence.txt")
occ <- occ[occ$species %in% todo$SPECIES_NAME,]
occ <- occ[occ$hasGeospatialIssues %in% FALSE, ]
occ <- occ[occ$hasCoordinate == TRUE, ]
occ <- occ[occ$occurrenceStatus == 'PRESENT', ]
occ <- occ[occ$basisOfRecord == 'HUMAN_OBSERVATION', ]
occ <- occ[occ$year %in% c(2000:2022), ]
occ <- occ[!is.na(occ$coordinateUncertaintyInMeters), ]
occ <- occ[occ$coordinateUncertaintyInMeters <=50000, ]

# The acceptedTaxon column can also refer to subspecies, we would like to work with species
subsp <- unique(occ$species)
all_occ <- occ 

for (i in subsp){
  # Get occurrences
  occurrences <- all_occ[which(all_occ$species == i), ]
  
  # Write the table
  fwrite(occurrences, 
        here::here( paste0("data/raw-data/Invertebrates/GBIF_DL/Coleoptera/",
                 gsub(' ', '_', i), ".csv")), 
         row.names = FALSE)
}




#######################################################################################
################### CLEAN OBSERVATION FROM MARIANNE'S CODE  ###########################
#######################################################################################
# Coordinate cleaner 
# Assembly and filtering of occurrence data that were extracted from their data sources in the previous script
# The cleaning procedure includes the following steps:
# 1. Aggregate data from different sources
# 3. Ensure that datasets are not overlapping
# 4. Remove suspect records using CoordinateCleaner
# 5. Rasterize on grid
# Cleaning of safeguard data is essentially the same but is included in the next script

# Functions
source("analyses/CodesMarianne/CD0_DATACLEANING_FUNCTIONS.R")

# Grid template
project_grid1k <- raster(here::here("data/raw-data/SIG/EUR11_1991-2020.tif"))[[1]]
crs(project_grid1k) <- CRS('+init=EPSG:3035')
project_grid_r <- rast(project_grid1k)
values(project_grid_r) <- NA

# EUROSTAT country references
EUROSTAT_Countries_1k <- shapefile(here::here("data/raw-data/SIG/EUROSTAT_Countries_buffered1k_WGS84_nng.shp"))

# Get files
dir.create(here::here('data/raw-data/Invertebrates/PostFiltering/Coleoptera/'))
dir.create(here::here('data/raw-data/Invertebrates/PostFiltering/Coleoptera/Species_rasters/'))
tables_all <- paste0(here::here(here::here('data/raw-data/Invertebrates/GBIF_DL/Coleoptera/')), list.files(here::here('data/raw-data/Invertebrates/GBIF_DL/Coleoptera/'), pattern = '.csv'))

# Apply standard filters  
# Save outputs
tables_prec <- list()
cleaning_report <- list()

for (species in 1:length(tables_all)){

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
  writeRaster(filter_result[[2]], paste0(here::here("data/raw-data/Invertebrates/PostFiltering/Coleoptera/Species_rasters/"), species_i),
              overwrite = TRUE)
  
}  


# Create summary dataframe
cleaning_report_df <- map_df(cleaning_report, ~as.data.frame(t(.)))
colnames(cleaning_report_df) <- c("Start", "Precision", "CC_coords", "CC_data", "Grid", "End")
cleaning_report_df$File <- tables_all

# Save
write.csv(cleaning_report_df, here::here('data/raw-data/Invertebrates/PostFiltering/Coleoptera/Coleoptera_CleaningSummary.csv'), 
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
write.csv(all_pfiltering, here::here('data/raw-data/Invertebrates/PostFiltering/Coleoptera/Coleoptera_GroupObs_AfterFilt.csv'),
          row.names = FALSE)
writeRaster(sampling_effort_filt, here::here('data/raw-data/Invertebrates/PostFiltering/Coleoptera/Coleoptera_SamplingEffort_AfterFilt.tif'))
writeRaster(species_richness_filt, here::here('data/raw-data/Invertebrates/PostFiltering/Coleoptera/Coleoptera_SpeciesRichness_AfterFilt.tif'))

