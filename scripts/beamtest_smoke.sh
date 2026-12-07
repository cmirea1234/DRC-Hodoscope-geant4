#!/usr/bin/env bash
# Build hodoscope-beamtest (Run 16240 source + Gaussian beam generator), then run a short
# 3 GeV e- job (20 T1&T2, Gaussian beam) and a 3 GeV job with the measured WC profile (10 T1&T2); validate both.  Condor only; never on the login host.
set -eo pipefail
repo=${BEAMTEST_REPO:-$PWD}
test -n "${_CONDOR_JOB_AD:-}"
case "$(hostname -s)" in cms|cms01|cms02|cms03) echo 'Refusing login host' >&2; exit 90;; esac
cd "$repo"
mkdir -p runs/beamtest_smoke
attempt=$(mktemp -d "$repo/runs/beamtest_smoke/job_${1}_${2}_XXXXXX")
exec > >(tee "$attempt/workflow.log") 2>&1
source scripts/knu_env.sh
set -u
py="$repo/.venv/bin/python"
cp "$_CONDOR_JOB_AD" "$attempt/job.ad"
{ date -u --iso-8601=seconds; hostname -f; g++ --version | head -1; geant4-config --version; git rev-parse HEAD; git status --short; } > "$attempt/environment.txt"
"$py" scripts/build_beamtest_source.py --output "$attempt/src"
cmake -S "$attempt/src" -B "$attempt/build" -DCMAKE_BUILD_TYPE=Release -DGeant4_DIR="$Geant4_DIR" > "$attempt/configure.log" 2>&1
cmake --build "$attempt/build" -j 2 > "$attempt/build.log" 2>&1
ldd "$attempt/build/hodoscope-beamtest" > "$attempt/linkage.txt"
if grep -q 'not found' "$attempt/linkage.txt"; then exit 91; fi
sha256sum "$attempt/build/hodoscope-beamtest" > "$attempt/binary_sha256.txt"
"$py" scripts/run_beamtest.py --seed 270312003 --target 20 --energy-gev 3 --binary "$attempt/build/hodoscope-beamtest" --output "$attempt/e3gev_20" --timeout-hours 2
"$py" scripts/validate_run16240_root.py "$attempt/e3gev_20" --channel-map "$attempt/src/RUN16240_CHANNEL_MAP.json"
"$py" scripts/run_beamtest.py --seed 270312004 --target 10 --energy-gev 3 --beam-profile wc --binary "$attempt/build/hodoscope-beamtest" --output "$attempt/e3gev_wc_10" --timeout-hours 2
"$py" scripts/validate_run16240_root.py "$attempt/e3gev_wc_10" --channel-map "$attempt/src/RUN16240_CHANNEL_MAP.json"
echo BEAMTEST_SMOKE_PASS
