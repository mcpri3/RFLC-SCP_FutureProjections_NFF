
####################################################################################
##################### CHECK MODELS THAT HAVE RUN ################################### 
####################################################################################
myData <- readxl::read_excel("data/raw-data/ListofSpecies.xlsx")
myData <- myData[myData$CLASS == 'Insecta',]

proj <- readr::read_delim(here::here("data/raw-data/ListofInvertebrates_FittedbyMT.txt"), delim = '\tab')
proj <- proj[grep('EMca_Raw', proj$file, fixed = T), ]
interm <- unlist(lapply(strsplit(proj$file, '_'), function(x) {return(x[1])}))
interm <- unlist(lapply(strsplit(interm, ' '), function(x) {return(paste(x[2:3], collapse = ' '))}))
proj$species <- unlist(lapply(strsplit(interm, '/Projections/'), function(x) {return(x[2])}))
proj$family <- unlist(lapply(strsplit(interm, '/Projections/'), function(x) {return(x[1])}))
sum(myData$SPECIES_NAME %in% proj$species)

myData.MT <- myData[myData$SPECIES_NAME %in% proj$species,]
myData.missing <- myData[!myData$SPECIES_NAME %in% proj$species,]
proj$file <- unlist(lapply(strsplit(proj$file, ' '), function(x) {return(paste(x[2], x[3], sep = ' '))}))

readr::write_csv(proj[proj$species %in% myData.MT$SPECIES_NAME,], 'data/raw-data/ShortList-of-fittedSDMs_MT.csv')

##################################################################################
############################## COPY IN MY FOLDER ################################# ==> LOCAL 
##################################################################################
# Copy in my folder the projected maps and models
done <- readr::read_csv(here::here("data/raw-data/ShortList-of-fittedSDMs_MT.csv"))
# current distribution maps 
write.table(c(paste0("/bettik/PROJECTS/pr-teembio/tzivanom/Results/ModelRun/", done$file)), here::here('data/raw-data/listfilestocopy.txt'), quote = T, row.names = F, col.names = F)
# xargs --arg-file=listfilestocopy.txt cp --target-directory=DistributionMaps/Current/ #cp directly on the cluster then download locally 

#Model fit needs to be copied using ClusterBatchRun_Rcode_CheckCopyPasteDoneFiles.R 

# Coleoptera : todo
col <- readr::read_csv("data/raw-data/Invertebrates/PostFiltering/Coleoptera/Coleoptera_CleaningSummary.csv")
col <- col[col$End >= 25, ]
col$species <- gsub('/Volumes/T9/RFLC-SCP_FutureProjections_NFF/data/raw-data/Invertebrates/GBIF_DL/Coleoptera/', '', col$File)
col$species <- gsub('.csv', '', col$species)
write.table(col, here::here('data/derived-data/BatchRun/List-of-species_FitSDMs.txt'), quote = F, row.names = F, col.names = F)

# Create needed directories for fitting coleoptera models
dir.create(here::here('data/derived-data/ModelRun'))
dir.create(here::here('data/derived-data/ModelRun/Coleoptera'))
dir.create(here::here('data/derived-data/ModelRun/Coleoptera/ModObj'))
dir.create(here::here('data/derived-data/ModelRun/Coleoptera/EvaluationReports'))
dir.create(here::here('data/derived-data/ModelRun/Coleoptera/Projections'))
dir.create(here::here('data/derived-data/ModelRun/Coleoptera/CheckMaps'))
dir.create(here::here('data/derived-data/ModelRun/Coleoptera/SummaryReport'))

#Once done copy current and future maps into the DistributionMaps folder 
# Current coleoptera 
files <- list.files(here::here('data/derived-data/ModelRun/Coleoptera/Projections/'))
files <- files[grep('EMca_Raw', files, fixed = T)]
file.copy(here::here(paste0('data/derived-data/ModelRun/Coleoptera/Projections/', files)), here::here('data/raw-data/DistributionMaps/Current/'))

# Future all 
combi <- expand.grid(gcm = c('UKESM1-0-LL','MPI-ESM1-2-HR', 'GFDL-ESM4'), scen = c('ssp1_nff_culture', 'ssp1_nff_nature', 'ssp1_nff_society', 'ssp3'))
combi$folder.from <- paste0(combi$gcm, '_', combi$scen) 
combi$folder.to <- paste0(combi$scen, '_', combi$gcm)
combi$folder.to <- gsub('ssp3', 'ssp3_ssp3', combi$folder.to, fixed = T)

# Coleoptera 
files <- list.files(here::here('data/derived-data/ModelRun/Coleoptera/ModObj/'), recursive = T)
files <- files[grep('_EMcaByTSS_mergedData_mergedRun_mergedAlgo.tif', files, fixed = T)]
files <- files[-grep('proj_CurrentEM', files, fixed = T)]
for (i in 1:nrow(combi)) {
  from <- combi$folder.from[i]
  to <- combi$folder.to[i]
  tocopy <- files[grep(from, files, fixed = T)]
  file.copy(here::here(paste0('data/derived-data/ModelRun/Coleoptera/ModObj/', tocopy)), here::here(paste0('data/raw-data/DistributionMaps/Future/', to)))
  tornm <- list.files(here::here(paste0('data/raw-data/DistributionMaps/Future/', to)))
  tornm.new <- gsub('_EMcaByTSS_mergedData_mergedRun_mergedAlgo', '', tornm, fixed = T)
  tornm.new <- gsub('.', '_', tornm.new, fixed = T)
  tornm.new <- gsub('_tif', '.tif', tornm.new, fixed = T)
  file.rename(here::here(paste0('data/raw-data/DistributionMaps/Future/', to, '/', tornm)), here::here(paste0('data/raw-data/DistributionMaps/Future/', to, '/', tornm.new))) 
}
# Other species 
files <- list.files(here::here('data/derived-data/ModelRun/'), recursive = T)
files <- files[-grep('Coleoptera', files, fixed = T)]
files <- files[grep('_EMcaByTSS_mergedData_mergedRun_mergedAlgo.tif', files, fixed = T)]
for (i in 1:nrow(combi)) {
  from <- combi$folder.from[i]
  to <- combi$folder.to[i]
  tocopy <- files[grep(from, files, fixed = T)]
  file.copy(here::here(paste0('data/derived-data/ModelRun/', tocopy)), here::here(paste0('data/raw-data/DistributionMaps/Future/', to)))
  tornm <- list.files(here::here(paste0('data/raw-data/DistributionMaps/Future/', to)))
  tornm.new <- gsub('_EMcaByTSS_mergedData_mergedRun_mergedAlgo', '', tornm, fixed = T)
  tornm.new <- gsub('.', '_', tornm.new, fixed = T)
  tornm.new <- gsub('_tif', '.tif', tornm.new, fixed = T)
  file.rename(here::here(paste0('data/raw-data/DistributionMaps/Future/', to, '/', tornm)), here::here(paste0('data/raw-data/DistributionMaps/Future/', to, '/', tornm.new))) 
}

# Final list of species 
col <- read.delim(here::here('data/derived-data/BatchRun/list-of-species_FitSDMs.txt'), sep = ' ', header = F)
done <- readr::read_csv(here::here("data/raw-data/ShortList-of-fittedSDMs_MT.csv"))
myData <- readxl::read_excel("data/raw-data/ListofSpecies.xlsx")
myData <- myData[myData$SPECIES_NAME %in% c(gsub('_', ' ', col$V8), done$species),]
openxlsx::write.xlsx(myData, here::here('data/raw-data/FinalListofSpecies_Insects.xlsx'))
