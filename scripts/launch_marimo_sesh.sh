#!/bin/bash
# set -euo pipefail

# Params that will never change across projects
MARIMO_PORT=2178
# REMOTE_USER="reeds05"
REMOTE_USER="${USER}"
REMOTE_HEAD="minerva13.hpc.mssm.edu"
LOG_DIR="${HOME}/logs"
DEFAULT_BUNDLE="expr"

# project specific param defaults
DEFAULT_NOTEBOOK_DIR="/sc/arion/projects/Tsankov_Normal_Lung/Niche.Benchmarking-Sid.Rotation/notebooks"
JOB_PROJECT="acc_Tsankov_Normal_Lung"
JOB_VENV="/sc/arion/projects/Tsankov_Normal_Lung/Niche.Benchmarking-Sid.Rotation/pyenv"

help() {
    echo "launch and interactive job with bsub
    Usage: $0 [OPTIONS]
    -b  bundle   use a bundled set options defined as a named bundle 
    -p  proj     project name
    -e  venv     which python venv to source inside the job
    -q  queue    which queue to launch the job on 
    -c  cores    number of cores to request
    -m  mem      how much RAM to request in Gb
    -t  time     Time requested for the job
    -h  help     print this message"
}

apply_bundle() {
    case "$1" in 
        test)
            JOB_QUEUE="express"
            JOB_CORES=1
            JOB_MEM=1
            JOB_TIME="1:00"
            ;;
        smol)
            JOB_QUEUE="express"
            JOB_CORES=3
            JOB_MEM=1
            JOB_TIME="3:00"
            ;;
        expr) 
            JOB_QUEUE="express"
            JOB_CORES=10
            JOB_MEM=2
            JOB_TIME="8:00"
            ;;
        dashboard) 
            JOB_QUEUE="express"
            JOB_CORES=10
            JOB_MEM=1
            JOB_TIME="1:00"
            ;;
        *)
            echo "Invalid bundle: ${bundle}" && help && exit 1
            ;;
    esac
}

make_job_script() {
    source ${JOB_VENV}/bin/activate
    py_version=$(python --version | cut -d' ' -f2 | cut -d'.' -f-2)
    echo "#!/bin/bash 
#BSUB -J ${JOB_NAME}
#BSUB -P ${JOB_PROJECT}
#BSUB -o ${LOG_DIR}/${JOB_NAME}.out  
#BSUB -e ${LOG_DIR}/${JOB_NAME}.err  
#BSUB -W ${JOB_TIME}
#BSUB -q ${JOB_QUEUE}
#BSUB -R rusage[mem=${JOB_MEM}GB] span[hosts=1]
#BSUB -n ${JOB_CORES}
#BSUB -cwd ${NOTEBOOK_DIR}

# Set your temp directory as the re_scratch folder
export TMPDIR="/sc/arion/scratch/${REMOTE_USER}/"
# Activate marimo env
ml proxies/1
module load miniforge3
conda deactivate
source ${JOB_VENV}/bin/activate
export PYTHONPATH=\"$(readlink -e ${JOB_VENV}/lib/python${py_version}/site-packages/):$PYTHONPATH\"
# open list of notebooks to edit
cd ${NOTEBOOK_DIR}
# marimo ${MARIMO_CMD} --sandbox --headless --host 0.0.0.0 --port ${MARIMO_PORT} --no-token
marimo ${MARIMO_CMD} --headless --host 0.0.0.0 --port ${MARIMO_PORT} --no-token" 
}

request_job() {
    apply_bundle "${DEFAULT_BUNDLE}"
    MARIMO_CMD="edit"
    MARIMO_PORT=2178
    LOCAL_PORT=3178
    while getopts "db:p:q:m:t:c:e:h" arg; do
        case $arg in
            d)
                apply_bundle "dashboard"  # minial resources needed for just the dashboard
                MARIMO_CMD="run ./"  # just run notebook dir as a dashboard, no code access
                MARIMO_PORT=2168
                LOCAL_PORT=3168
                ;;
            b) apply_bundle "${OPTARG}" ;;
            p) JOB_PROJECT="${OPTARG}" ;;
            q) JOB_QUEUE="${OPTARG}" ;;
            m) JOB_MEM="${OPTARG}" ;;
            t) JOB_TIME="${OPTARG}" ;;
            c) JOB_CORES="${OPTARG}" ;;
            e) JOB_VENV="$(readlink -e "${OPTARG}")" ;;
            h) help && exit 0 ;;
        esac
    done
    shift "$((OPTIND-1))"
    if [[ -z "${1}" ]]; then 
        NOTEBOOK_DIR="${DEFAULT_NOTEBOOK_DIR}" 
    else
        NOTEBOOK_DIR="$(readlink -e "${1}")"
    fi
    echo "${NOTEBOOK_DIR}"
    # [[ -z "${notebook_name}" ]] && echo "Must supply notebook name" && exit 1
    # launch job running headless marimo pointed at the desire notebook 
    # JOB_NAME="$(date +'%Y.%m.%d_%H:%M')-marimo-${notebook_name}"
    JOB_NAME="$(date +'%Y.%m.%d_%H:%M')-marimo"
    script_file="$(mktemp)"
    make_job_script >| ${script_file}
    bsub < ${script_file}
    # print job params
    # JOB_ID="$(bjobs -noheader -o jobid -J "${JOB_NAME}")"
    echo "job_name:   ${JOB_NAME}"
    echo "job_queue:  ${JOB_QUEUE}"
    echo "job_memory: rusage[mem=${JOB_MEM}GB] span[hosts=1]"
    echo "job_time:   ${JOB_TIME}"
    echo "job_cores:  ${JOB_CORES}"
    echo "tmp script: ${script_file}"
    REMOTE_NODE=""
    job_status=""
    while [[ "${job_status}" != 'RUN' ]]; do
        job_status=$(bjobs -noheader -o stat -J "${JOB_NAME}" 2> /dev/null || exit 1)
        # echo ${job_status}
        REMOTE_NODE="$(bjobs -J "${JOB_NAME}" -noheader -o 'exec_host')"
        # access_token="$(bpeek -J "${JOB_NAME}" | grep -o 'access_token=.*$' | head -1 | cut -d'=' -f2)"
        sleep 2
    done
    # wait untill job actually starts to fetch info
    # bwait -w "started(${JOB_NAME})" && sleep 1 # wait for marimo job to actually start
    # while :; do
    #     job_status=$(bjobs -noheader -o stat -J "${JOB_NAME}" 2> /dev/null || exit 1)
    #     case "${job_status}" in
    #         RUN) 
    #             # peek last job to get marimo access token
    #             # access_token=""
    #             # while [[ -z "${access_token}" ]]; do
    #             #     access_token="$(bpeek -J "${JOB_NAME}" | grep -o 'access_token=.*$' | head -1 | cut -d'=' -f2)"
    #             #     sleep 1
    #             # done
    #             break 
    #             ;;
    #     esac
    #     sleep 1
    # done
    # get which node the job is running on, needed for ssh port fwd
    # print ssh cmd to run on my local machine to connect to the compute node so the notebook works
    echo "ssh -N -L 127.0.0.1:${LOCAL_PORT}:0.0.0.0:${MARIMO_PORT} -J ${REMOTE_USER}@${REMOTE_HEAD} ${REMOTE_USER}@${REMOTE_NODE}"
    # print url that actually works for my browser
    # echo "http://localhost:${LOCAL_PORT}?access_token=${access_token}"
    echo "http://localhost:${LOCAL_PORT}"
}

request_job "$@"

