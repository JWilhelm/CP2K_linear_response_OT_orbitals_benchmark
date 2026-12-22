#!/bin/bash
# usage: run_case.sh <cp2k.psmp> <version> <case> <MPI ranks>; results go to runs/<version>/<case>/
bin=$1; version=$2; c=$3; ranks=$4
here=$(cd "$(dirname "$0")" && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$here/runs/$version/$c; rm -rf "$out"; mkdir -p "$out"; cp "$here/cases/$c/run.inp" "$out/"
(cd "$out" && nice -n 10 mpirun -x OMP_NUM_THREADS -x OPENBLAS_NUM_THREADS -x MKL_NUM_THREADS --bind-to none -n "$ranks" "$bin" -i run.inp -o run.out > run.stdout 2>&1 < /dev/null)
find "$out" -name 'response*' ! -name '*.data' -delete; rm -f "$out"/response-*.ener
echo "$version $c done"
