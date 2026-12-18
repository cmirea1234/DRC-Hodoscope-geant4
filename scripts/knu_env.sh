#!/usr/bin/env bash
# Source this file from either the checkout or a Condor job.
knu_repo=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd) || return 1
knu_g4="$knu_repo/build-knu/geant4-11.4.1-patched"
if [[ ! -f "$knu_g4/BUILD_COMPLETE" || ! -r "$knu_g4/bin/geant4.sh" ]]; then
    echo "Missing or incomplete Geant4 installation at $knu_g4. See condor/knu_geant4_build.sub." >&2
    return 1
fi
if [[ ! -x "$knu_repo/.venv/bin/python" ]]; then
    echo "Missing $knu_repo/.venv/bin/python. Create the project virtual environment first." >&2
    return 1
fi
knu_gcc_setup=/cvmfs/sft.cern.ch/lcg/releases/gcc/11.3.0/x86_64-el9/setup.sh
[[ -r "$knu_gcc_setup" ]] || { echo "Missing CVMFS compiler setup: $knu_gcc_setup" >&2; return 1; }
source "$knu_gcc_setup"
export PATH="/cvmfs/sft.cern.ch/lcg/releases/CMake/3.30.6-34165/x86_64-el9-gcc11-opt/bin:/cvmfs/sft.cern.ch/lcg/releases/git/2.29.2-daa17/x86_64-el9-gcc11-opt/bin:$PATH"
source "$knu_g4/bin/geant4.sh"
export Geant4_DIR="$knu_g4/lib/cmake/Geant4"
if [ ! -f "$Geant4_DIR/Geant4Config.cmake" ]; then export Geant4_DIR="$knu_g4/lib64/cmake/Geant4"; fi
[[ -r "$Geant4_DIR/Geant4Config.cmake" ]] || { echo "Missing Geant4Config.cmake under $knu_g4" >&2; return 1; }
export CMAKE_PREFIX_PATH="$knu_g4"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONNOUSERSITE=1
unset PYTHONPATH PYTHONHOME CPLUS_INCLUDE_PATH C_INCLUDE_PATH
