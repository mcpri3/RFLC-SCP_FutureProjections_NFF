#!/bin/bash -x

## define some bash options : exit the script as soon as a function return an error
set -e
## load ciment environment and required modules
source /applis/site/guix-start.sh

## run the julia script with arguments 
julia --threads auto ./ClusterBatchRun_JuliaScript_OmniscapeRun.jl ${2} ${3} ${4} ${5} ${6} ${7} ${8}
## quit the script
exit $?

## gridsub -f ClusBaRu_OmniRun.jdl