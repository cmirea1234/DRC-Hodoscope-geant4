#!/usr/bin/env bash
# One beam-test production task: run_beamtest.py + validation with an already-built binary.
# Args: CAMPAIGN SEED TARGET BUILD ENERGY_GEV CLUSTER PROC [extra run_beamtest.py options]
set -eo pipefail
repo=${BEAMTEST_REPO:-$PWD}
test -n "${_CONDOR_JOB_AD:-}"
case "$(hostname -s)" in cms|cms01|cms02|cms03) echo 'Refusing login host' >&2; exit 90;; esac
test "$#" -ge 7
campaign=$1 seed=$2 target=$3 build=$4 energy=$5 cluster=$6 proc=$7
extra=("${@:8}")
cd "$repo"
source scripts/knu_env.sh
set -u
py="$repo/.venv/bin/python"
out="$campaign/E${energy}GeV/task_${proc}_seed${seed}_${cluster}"
mkdir -p "$campaign/E${energy}GeV"
"$py" scripts/run_beamtest.py --seed "$seed" --target "$target" --energy-gev "$energy" --binary "$build/build/hodoscope-beamtest" --output "$out" --timeout-hours 5 "${extra[@]}"
if [[ " ${extra[*]:-} " == *" --exit-scoring "* ]]; then
  "$py" scripts/validate_beamtest_exit.py "$out"
else
  "$py" scripts/validate_run16240_root.py "$out" --channel-map "$build/src/RUN16240_CHANNEL_MAP.json"
fi
echo BEAMTEST_TASK_PASS "$out"
