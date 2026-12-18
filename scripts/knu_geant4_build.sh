#!/usr/bin/env bash
set -eo pipefail
[[ -r "${_CONDOR_JOB_AD:-}" ]] || { echo "Submit with condor/knu_geant4_build.sub" >&2; exit 90; }
case "$(hostname -s)" in cms|cms01|cms02|cms03) echo 'Refusing login host' >&2; exit 90;; esac
cd "${RUN16240_REPO:-$PWD}"
repo=$PWD
py="$repo/.venv/bin/python"
archive="$repo/build-knu/geant4-v11.4.1.tar.gz"
install="$repo/build-knu/geant4-11.4.1-patched"
setup=/cvmfs/sft.cern.ch/lcg/views/LCG_108_geant4ext20250725/x86_64-el9-gcc11-opt/setup.sh
[[ -x "$py" ]] || { echo "Missing $py. Create the project virtual environment first." >&2; exit 1; }
[[ -r "$archive" ]] || { echo "Missing Geant4 source archive: $archive" >&2; exit 1; }
[[ -r "$setup" ]] || { echo "Missing CVMFS build environment: $setup" >&2; exit 1; }
[[ ! -e "$install" ]] || { echo "Refusing to overwrite existing installation: $install" >&2; exit 1; }
record=$(mktemp -d "$repo/runs/knu_geant4_build/geant4_${1}_${2}_XXXXXX")
exec > >(tee "$record/workflow.log") 2>&1
source "$setup"
unset PYTHONPATH PYTHONHOME CPLUS_INCLUDE_PATH C_INCLUDE_PATH
export PATH="/cvmfs/sft.cern.ch/lcg/releases/git/2.29.2-daa17/x86_64-el9-gcc11-opt/bin:$PATH"
set -u
work="$repo/build-knu/$(basename "$record")"
mkdir -p "$work"
cp "$_CONDOR_JOB_AD" "$record/job.ad"
hostname -f > "$record/hostname.txt"
g++ --version > "$record/compiler.txt"
mkdir "$work/source"
printf '%s  %s\n' '99dcf5f9d4f806fb8c4fde85cb2674a42e4ca19833143464ff7efa55c1852140' "$archive" | sha256sum -c -
tar -xzf "$archive" -C "$work/source" --strip-components=1
"$py" "$repo/scripts/apply_geant4_patches.py" --source "$work/source" --apply
cp "$work/source/applied_patches.json" "$record/applied_patches.json"
cpus=$(awk '$1 == "RequestCpus" {print $3;exit}' "$_CONDOR_JOB_AD")
test "$cpus" = 8
cmake -S "$work/source" -B "$work/build" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_STANDARD=17 -DCMAKE_INSTALL_PREFIX="$install" -DGEANT4_BUILD_MULTITHREADED=OFF -DGEANT4_USE_SYSTEM_EXPAT=OFF -DGEANT4_USE_SYSTEM_CLHEP=OFF -DGEANT4_USE_SYSTEM_ZLIB=OFF -DGEANT4_USE_GDML=OFF -DGEANT4_USE_HDF5=OFF -DGEANT4_USE_QT=OFF -DGEANT4_USE_OPENGL_X11=OFF -DGEANT4_USE_RAYTRACER_X11=OFF -DGEANT4_INSTALL_EXAMPLES=OFF -DGEANT4_INSTALL_DATA=OFF -DGEANT4_INSTALL_DATADIR=/cvmfs/geant4.cern.ch/share/data 2>&1 | tee "$record/configure.log"
"$py" "$repo/scripts/measure_command.py" --output "$record/build.resources.txt" -- cmake --build "$work/build" -j "$cpus" > "$record/build.log" 2>&1
cmake --install "$work/build" > "$record/install.log" 2>&1
cp "$work/build/CMakeCache.txt" "$record/CMakeCache.txt"
"$install/bin/geant4-config" --version > "$record/version.txt"
sha256sum "$install"/lib*/libG4*.so > "$record/library_sha256.txt"
cp "$record/applied_patches.json" "$install/applied_patches.json"
printf '%s\n' "$record" > "$install/BUILD_COMPLETE"
echo GEANT4_BUILD_COMPLETE
