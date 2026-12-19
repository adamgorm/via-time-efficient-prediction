#!/usr/bin/env bash
## Run one seed per process. Each log stays with the protected outputs.
set -euo pipefail
umask 077
script="$1"
method="$2"
mkdir -p output/v14/logs
export OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export RCPP_PARALLEL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 STAN_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MC_CORES=1 N_CORES=1

xargs -n 1 -P "${N_JOBS:-5}" bash -c '
    seed="$3"
    echo "Running $2 for seed $seed"
    SEED="$seed" Rscript --vanilla "$1" all "$seed" \
        > "output/v14/logs/$2_$seed.log" 2>&1
' _ "$script" "$method" < seeds.txt
