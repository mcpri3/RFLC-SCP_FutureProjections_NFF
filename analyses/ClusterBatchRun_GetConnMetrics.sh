#!/bin/bash -x

## define some bash options : exit the script as soon as a function return an error
set -e
## load ciment environment and required modules
source /applis/site/guix-start.sh

## run the julia script with arguments 
R CMD BATCH "--args ${2} ${3} ${4} ${5} ${6} ${7} ${8} ${9}" ClusterBatchRun_Rcode_GetConnMetrics.R /dev/stdout 
## quit the script
exit $?

