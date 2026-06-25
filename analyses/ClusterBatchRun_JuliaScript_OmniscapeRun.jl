filepathout = string("/bettik/primam/RFLC-SCP_FutureProjections_NFF/data/derived-data/OmniscapeOutput/OmniscapeOutput_", ARGS[1], "_TransfoCoef_", ARGS[2], "_SuitThreshold_", ARGS[3], "_DispDist_", ARGS[4], "_", ARGS[5], "_", ARGS[6], "_", ARGS[7], "/normalized_cum_currmap.tif")

if !isfile(filepathout)
filepath = string("/bettik/primam/RFLC-SCP_FutureProjections_NFF/data/derived-data/OmniscapeParamFiles/IniFile_", ARGS[1], "_TransfoCoef_", ARGS[2], "_SuitThreshold_", ARGS[3], "_DispDist_", ARGS[4], "km_", ARGS[5], "_", ARGS[6], "_", ARGS[7], ".ini")
using Omniscape
run_omniscape(filepath)
end