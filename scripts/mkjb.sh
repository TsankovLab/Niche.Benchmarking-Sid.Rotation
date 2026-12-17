#!/bin/bash
# set -euo pipefail

help() {
    echo "launch and interactive job with bsub
    Usage: $0 [OPTIONS]
    -p  proj     project name
    -b  bundle   use a bundled set options defined as a named preset 
    -q  queue    which queue to launch the job on 
    -c  cores    number of cores to request
    -m  mem      how much RAM to request in Gb
    -t  time     Time requested for the job
    -h  help     print this message"
}

apply_preset() {
    case "$1" in 
        sm_int) 
            JOB_QUEUE="interactive"
            JOB_CORES=10
            JOB_MEM=2
            JOB_TIME="12:00"
            PROJ="acc_Tsankov_Normal_Lung"
            ;;
        compile) 
            JOB_QUEUE="interactive"
            JOB_CORES=5
            JOB_MEM=1
            JOB_TIME="1:00"
            PROJ="acc_Tsankov_Normal_Lung"
            ;;
        *)
            echo "Invalid preset: ${preset}" && help && exit 1
            ;;
    esac
}

request_job() {
    apply_preset "sm_int"
    while getopts "q:m:t:c:b:p:h" arg; do
        case $arg in
            b) apply_preset "${OPTARG}" ;;
            p) PROJ="${OPTARG}" ;;
            q) JOB_QUEUE="${OPTARG}" ;;
            m) JOB_MEM="${OPTARG}" ;;
            t) JOB_TIME="${OPTARG}" ;;
            c) JOB_CORES="${OPTARG}" ;;
            h) help && exit 0 ;;
        esac
    done
    shift "$((OPTIND-1))"
    echo "-P ${PROJ} -q ${JOB_QUEUE} -R rusage[mem=${JOB_MEM}GB] -n ${JOB_CORES} -W ${JOB_TIME}" 
    bsub -P ${PROJ} -q ${JOB_QUEUE} -R rusage[mem=${JOB_MEM}GB] -n ${JOB_CORES} -W ${JOB_TIME} -Is bash
}

request_job "$@"

