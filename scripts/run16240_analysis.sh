#!/usr/bin/env bash
# KNU shared filesystem. Isolate outputs of concurrent analysis jobs.
set -eo pipefail
[[ -r "${_CONDOR_JOB_AD:-}" ]] || { echo 'Submit condor/run16240_analysis.sub' >&2; exit 90; }
case "$(hostname -s)" in cms|cms01|cms02|cms03) echo 'Refusing login host' >&2; exit 90;; esac
export RUN16240_RESULTS="${RUN16240_RESULTS:-$PWD/runs/run16240_analysis/job_${1}_${2}}"
shift 2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONNOUSERSITE=1
source analysis/run16240/code/setup_env.sh
exec python3 analysis/run16240/code/run_analysis.py "$@"
