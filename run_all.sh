#!/bin/bash
# usage: run_all.sh <cp2k.psmp> <version> <cases at the same time> [<list of cases>]
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
here=$(cd "$(dirname "$0")" && pwd)
bin=$1; version=$2; n=$3; list=${4:-$here/cases/list.txt}
xargs -P "$n" -L 1 "$here/run_case.sh" "$bin" "$version" < "$list"
echo ALL DONE
