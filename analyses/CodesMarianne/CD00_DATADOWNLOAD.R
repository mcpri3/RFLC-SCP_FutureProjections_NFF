library(rgbif)
# Get columns for download
GBIF_download_keys <- gbif_taxon_match[ , c(20, 13, 2)]

# Prepare GBIF query
GBIF_query <- pred_and(
  pred_in("TAXON_KEY", GBIF_download_keys$speciesKey),
  pred("HAS_GEOSPATIAL_ISSUE", FALSE),
  pred("HAS_COORDINATE", TRUE),
  pred("OCCURRENCE_STATUS","PRESENT"),
  pred("BASIS_OF_RECORD", "HUMAN_OBSERVATION"),
  pred_lte("year", 2022),
  pred_gte("year", 2000),
  pred_within("POLYGON((-45 21,65 21,65 73,-45 73,-45 21))"),
  pred_lte("COORDINATE_UNCERTAINTY_IN_METERS", 50000)
)

# Launch download
GBIF_download <- occ_download(GBIF_query)
GBIF_done <- occ_download_get('0027924-241126133413365',
                              path = "E:/GBIF_INVERTEBRATE_RAW/RANGE_CONSTRAINTS_DL/",
                              overwrite = TRUE) %>%
  occ_download_import(path = "E:/GBIF_INVERTEBRATE_RAW/RANGE_CONSTRAINTS_DL/")