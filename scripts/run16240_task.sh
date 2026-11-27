#!/usr/bin/env bash
# One production task: run_run16240.py + validation with a frozen, already-built binary.
set -eo pipefail
repo=${RUN16240_REPO:-$PWD}
test -n "${_CONDOR_JOB_AD:-}"
case "$(hostname -s)" in cms|cms01|cms02|cms03) echo 'Refusing login host' >&2; exit 90;; esac
test "$#" -ge 6
campaign=$1 seed=$2 target=$3 build=$4 cluster=$5 proc=$6 source_model=${7:-target_backproject}
extra=("${@:8}")   # optional run_run16240.py options, e.g. fibre lengths
cd "$repo"
if [[ -f build-env.sh ]]; then
  source build-env.sh
else
  source scripts/knu_env.sh
fi
set -u
py="$repo/.venv/bin/python"
out="$campaign/task_${proc}_seed${seed}_${cluster}"
"$py" scripts/run_run16240.py --seed "$seed" --target "$target" --binary "$build/build/hodoscope-run16240" --output "$out" --timeout-hours 10 --source-model "$source_model" "${extra[@]}"
"$py" scripts/validate_run16240_root.py "$out" --channel-map "$build/src/RUN16240_CHANNEL_MAP.json"
echo RUN16240_TASK_PASS "$out"
