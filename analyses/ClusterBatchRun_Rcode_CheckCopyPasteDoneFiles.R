done <- readr::read_csv(here::here("/bettik/primam/RFLC-SCP_FutureProjections_NFF/data/raw-data/ShortList-of-fittedSDMs_MT.csv"))

for (s in done$species) {
  sp <- gsub(' ', '.', s)
  fam <- done$family[done$species == s]
dir.create(paste0("/bettik/primam/RFLC-SCP_FutureProjections_NFF/data/derived-data/ModelRun/", sp))
file.copy(paste0("/bettik/PROJECTS/pr-teembio/tzivanom/Results/ModelRun/", fam, "/ModObj/", sp, '/models'),
          paste0("/bettik/primam/RFLC-SCP_FutureProjections_NFF/data/derived-data/ModelRun/", sp), recursive = T)
file.copy(paste0("/bettik/PROJECTS/pr-teembio/tzivanom/Results/ModelRun/", fam, "/ModObj/", sp, '/', sp, '.C1.models.out'),
          paste0("/bettik/primam/RFLC-SCP_FutureProjections_NFF/data/derived-data/ModelRun/", sp))
file.copy(paste0("/bettik/PROJECTS/pr-teembio/tzivanom/Results/ModelRun/", fam, "/ModObj/", sp, '/', sp, '.C1.ensemble.models.out'),
          paste0("/bettik/primam/RFLC-SCP_FutureProjections_NFF/data/derived-data/ModelRun/", sp))
file.copy(paste0("/bettik/PROJECTS/pr-teembio/tzivanom/Results/ModelRun/", fam, "/ModObj/", sp, '/.BIOMOD_DATA'),
          paste0("/bettik/primam/RFLC-SCP_FutureProjections_NFF/data/derived-data/ModelRun/", sp), recursive = T)

}
