#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 4 || ! $1 =~ ^-?[0-9]+([.][0-9]+)?$ || ! $2 =~ ^[1-9][0-9]*$ || ! $3 =~ ^[1-9][0-9]*$ ]]; then
    echo 'Usage: bash job.sh Y_MM EVENTS SEED NEW_OUTPUT_DIR' >&2
    exit 2
fi
src=$(cd "${TRIGGER_ROOT:?Set TRIGGER_ROOT to the patched Trigger checkout}" && pwd)
tools_dir=$(cd "$(dirname "$0")" && pwd)
build=$(cd "${TRIGGER_BUILD_DIR:-$src/build}" && pwd)
[[ -x $build/CBDsim/CBDsim && -r $build/rootIO/librootIO.so && -d $src/analysis/reference/pmt_r2076 ]]
mkdir -p -- "$(dirname -- "$4")"
mkdir -- "$4"
cd -- "$4"
ln -s -- "$src/analysis" analysis
export LD_LIBRARY_PATH="$build/rootIO${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export CBDsim_STATS="$build/CBDsim/stats"
export CBDsim_PROTO_SCAN_S_MM=0 CBDsim_PROTO_NO_LG=1 CBDsim_PROTO_NO_LG_ROUND_WINDOW=1 G4RUN_MANAGER_TYPE=MT
cat > run.mac <<EOF
/vis/disable
/run/numberOfThreads 1
/run/initialize
/run/verbose 0
/gun/particle mu-
/gun/energy 4 GeV
/gun/position 0 $1 0 mm
/gun/direction 0 0 1
/run/beamOn $2
EOF
"$build/CBDsim/CBDsim" run.mac "$3" events > simulation.log 2>&1
grep -Fq 'sensor=R2076-round' simulation.log
python3 "$tools_dir/extract.py" "events_$3.root" "$build/rootIO/librootIO.so" map.npz
