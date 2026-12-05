#!/bin/bash
# usage: harness/run.sh <Geant4 11.5.0 install prefix> [build dir]
# Regenerates the patched class copies in gen/ (needs G4ROOT=<Geant4 11.5.0 source root>), builds the reproducers into build/.
# Run through an environment that provides the compilers and the Geant4 datasets.
set -e
H="$(cd "$(dirname "$0")/.." && pwd)"
: "${G4ROOT:?set G4ROOT to the Geant4 11.5.0 source root}"
G=$1; B=${2:-$H/build}
mk() { python3 "$H/harness/make_copy.py" "$G4ROOT" "$@"; }
mk $H/gen/pat_a Pa meanfield $H/A_cluster_merge/fix.patch
mk $H/gen/pat_c Pc groundstate $H/C_inertia_tensor/fix.patch
mk $H/gen/lk Lk reaction $H/G_decay_leak/fix.patch
mk $H/gen/un_r Un reaction
mk $H/gen/pa_r Pa reaction $H/A_cluster_merge/fix.patch
export LD_LIBRARY_PATH=$G/lib:$LD_LIBRARY_PATH
cmake -S $H -B $B -G Ninja -DGeant4_DIR=$G/lib/cmake/Geant4 -DCMAKE_PREFIX_PATH="$G;$CONDA_PREFIX" -DQMD_REF=$H/ref -DCMAKE_BUILD_TYPE=Release
cmake --build $B
