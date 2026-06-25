
lst.param <- read.table(here::here('data/derived-data/BatchRun/list-of-params-for-batchrun-step2.txt'))
lst.param <- paste0('EcologicalContinuities_', lst.param[, 2], '_TransfoCoef_', 
                    lst.param[, 3], '_SuitThreshold_', lst.param[, 4], '_DispDist_', lst.param[, 5], 'km_NormFlowThreshold_', 
                    lst.param[, 6], '_' , lst.param[, 7], '_' , lst.param[, 8], '_', lst.param[, 9], '.tif')


library(doParallel)
registerDoParallel(cores=20)

all.area <- foreach::foreach(l=lst.param) %dopar% {
  rr <- terra::rast(here::here(paste0('outputs/EcologicalContinuities/Raster/', l)))
  area <- sum(na.omit(terra::values(rr)))
  return(data.frame(file = l, area.km2 = area))
}
all.area <- do.call(rbind, all.area)
all.area$file <- gsub('EcologicalContinuities_', '', all.area$file, fixed = T)
nme <- strsplit(all.area$file, '_')
nme <- lapply(nme, function(x){
  return(data.frame(Species = paste(x[1], x[2], collapse = '_'), TransfoCoef = x[4], SuitThreshold = x[6],
                    DispDist = x[8], NormFlowThreshold = x[10], Time = x[11], ssp = x[12], gcm = x[13]))
} )
nme <- do.call(rbind, nme)
all.area <- cbind(nme, all.area)
all.area.trans <-  all.area[, colnames(all.area) != 'file' ]

openxlsx::write.xlsx(all.area, file = here::here('outputs/Indicators/EcologicalContinuitiesArea.xlsx'))
