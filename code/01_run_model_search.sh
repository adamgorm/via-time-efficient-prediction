#!/usr/bin/env bash
# Process seeds in order, running each seed's unfinished folds in parallel.
set -euo pipefail
umask 077
cd "$(dirname "${BASH_SOURCE[0]}")"

log() { printf '[%(%F %T)T] %s\n' -1 "$*" >&2; }
die() { log "$*"; exit 1; }
has_files() {
    local file
    for file in "$@"; do [[ -f "$file" && -s "$file" ]] || return 1; done
}
has_files config.R seeds.txt 02_prepare_data.R 03_fit_reference_by_fold.R 04_forward_search_by_fold.R ||
    die "Missing or empty model search script, config or seed list"

config=$(Rscript --vanilla -e 'invisible(capture.output(source("config.R")))
    cat(file.path("output", paste0("v", output_version_nr)), n_folds)')
read -r V_DIR N_FOLDS <<< "$config"
cores=${PER_FOLD_CORES:-3}
[[ $V_DIR =~ ^output/v[0-9]+$ && $N_FOLDS =~ ^[1-9][0-9]*$ ]] || die "Invalid config.R settings"
[[ $cores =~ ^[1-9][0-9]*$ ]] || die "Invalid PER_FOLD_CORES"

seeds=$(awk '
    { sub(/\r$/, "") }
    /^[[:space:]]*($|#)/ { next }
    NF != 1 || $1 !~ /^[1-9][0-9]*$/ || seen[$1]++ { exit 1 }
    { print $1; n++ }
    END { if (n != 200) exit 1 }
' seeds.txt) || die "Expected 200 distinct positive integer seeds"

# Give each background job a process group so an interrupt reaches R as well.
set -m
interrupt() {
    trap '' INT TERM
    local pid
    for pid in $(jobs -pr); do kill -TERM -- "-$pid" 2>/dev/null || true; done
    wait
    die "Model search interrupted"
}
trap interrupt INT TERM

run_r() {
    local threads=$1 logfile=$2
    shift 2
    log "Seed $seed running $* with $threads threads"
    export SEED=$seed OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE
    export OMP_NUM_THREADS=$threads OPENBLAS_NUM_THREADS=$threads MKL_NUM_THREADS=$threads
    export VECLIB_MAXIMUM_THREADS=$threads BLIS_NUM_THREADS=$threads NUMEXPR_NUM_THREADS=$threads
    export RCPP_PARALLEL_NUM_THREADS=$threads MC_CORES=$threads N_CORES=$threads STAN_NUM_THREADS=$threads
    printf 'Seed %s running %s\n' "$seed" "$*" > "$logfile"
    Rscript --vanilla "$@" >> "$logfile" 2>&1
}

fold_paths() {
    fit="$idir/dat_fit_list_$1.rds"
    search="$idir/forward_search_fold_$1.rds"
    fit_log="$slog/03_fit_reference_fold_$1.log"
    search_log="$slog/04_forward_search_fold_$1.log"
}

run_fold_pipeline() {
    fold_paths "$1"
    if [[ ! -e "$fit" ]]; then
        run_r "$cores" "$fit_log" 03_fit_reference_by_fold.R "$1"
        has_files "$fit" "$fit_log" || die "Missing fit or log for seed $seed fold $1"
    fi
    run_r "$cores" "$search_log" 04_forward_search_by_fold.R "$1"
    has_files "$search" "$search_log" || die "Missing search or log for seed $seed fold $1"
}

for seed in $seeds; do
    pdir="$V_DIR/s$seed/processed_data"
    idir="$V_DIR/s$seed/intermediate_results"
    slog="$V_DIR/logs/model_search/seed_$seed"
    mkdir -p "$pdir" "$idir" "$slog"
    prep=("$pdir"/{dat,family,predictors_time_vec,predictors_time_tib}.rds "$idir/folds.rds" "$slog/02_prepare_data.log")
    if ! has_files "${prep[@]}"; then
        for file in "$idir"/{dat_fit_list,forward_search_fold}_*.rds; do
            [[ ! -e "$file" ]] || die "Seed $seed has model outputs without complete preparation"
        done
        run_r 1 "$slog/02_prepare_data.log" 02_prepare_data.R &
        wait "$!" && has_files "${prep[@]}" || die "Preparation failed for seed $seed. See $slog"
    fi

    # Check every saved stage before starting new work. Script 22 needs both logs.
    pending=()
    for ((f=1; f<=N_FOLDS; f++)); do
        fold_paths "$f"
        [[ ! -e "$fit" ]] || has_files "$fit" "$fit_log" || die "Invalid fit or missing log for seed $seed fold $f"
        if [[ -e "$search" ]]; then
            has_files "$fit" "$search" "$search_log" || die "Incomplete search for seed $seed fold $f"
        else
            pending+=("$f")
        fi
    done
    if (( ! ${#pending[@]} )); then log "Seed $seed complete. Skipping"; continue; fi
    for f in "${pending[@]}"; do run_fold_pipeline "$f" & pids[f]=$!; done
    failed=0
    for f in "${pending[@]}"; do
        wait "${pids[f]}" || { log "Seed $seed fold $f failed. See $slog"; failed=1; }
    done
    (( failed == 0 )) || exit 1
done
log "Model search complete. Logs in $V_DIR/logs/model_search"
