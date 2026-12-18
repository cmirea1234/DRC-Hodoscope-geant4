#!/usr/bin/env bash
# Build hodoscope-run16240 from a freshly generated source tree, then run the
# 5-trigger regression seed.  Condor only; never on the login host.
set -eo pipefail
repo=${RUN16240_REPO:-$PWD}
test -n "${_CONDOR_JOB_AD:-}"
case "$(hostname -s)" in cms|cms01|cms02|cms03) echo 'Refusing login host' >&2; exit 90;; esac
cd "$repo"
mkdir -p runs/run16240_smoke
attempt=$(mktemp -d "$repo/runs/run16240_smoke/job_${1}_${2}_XXXXXX")
exec > >(tee "$attempt/workflow.log") 2>&1
source scripts/knu_env.sh
set -u
py="$repo/.venv/bin/python"
cp "$_CONDOR_JOB_AD" "$attempt/job.ad"
{ date -u --iso-8601=seconds; hostname -f; g++ --version | head -1; geant4-config --version; git rev-parse HEAD; git status --short; } > "$attempt/environment.txt"
"$py" scripts/build_run16240_source.py --output "$attempt/src"
cmake -S "$attempt/src" -B "$attempt/build" -DCMAKE_BUILD_TYPE=Release -DGeant4_DIR="$Geant4_DIR" > "$attempt/configure.log" 2>&1
cmake --build "$attempt/build" -j 2 > "$attempt/build.log" 2>&1
ctest --test-dir "$attempt/build" --output-on-failure --no-tests=error -V
ldd "$attempt/build/hodoscope-run16240" > "$attempt/linkage.txt"
if grep -q 'not found' "$attempt/linkage.txt"; then exit 91; fi
sha256sum "$attempt/build/hodoscope-run16240" > "$attempt/binary_sha256.txt"
"$py" scripts/run_run16240.py --seed 261026304 --target 5 --binary "$attempt/build/hodoscope-run16240" --output "$attempt/run16240_5" --timeout-hours 2
"$py" scripts/validate_run16240_root.py "$attempt/run16240_5" --channel-map "$attempt/src/RUN16240_CHANNEL_MAP.json"
echo RUN16240_SMOKE_PASS
