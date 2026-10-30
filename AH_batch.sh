#!/bin/bash
#
# Run the horizon finder over every polly run under one or more directories.
#
#   ./AH_batch.sh                             the BATCHES list below
#   ./AH_batch.sh DIR                         one batch dir
#   ./AH_batch.sh DIR1 DIR2 DIR3              several
#   ./AH_batch.sh ../polly/batch              every batch below it, recursively
#   ./AH_batch.sh ../polly/batch --resume     skip runs that already finished
#   ./AH_batch.sh ../polly/batch --dry-run    list what would run, do nothing
#
# A run directory is identified by holding a params.dat, so the arguments can be
# batch dirs, trees of batch dirs, or individual runs, in any mix. Discovery is
# by find rather than a fixed number of glob levels, which is what lets
# ../polly/batch pull in paper-sph/rho3-00, paper-bag/rho6-00 and the rest in
# one go.

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
BINARY="$SCRIPT_DIR/ahfinder"
# ---------------------------------------------------------------------------
# Batch list - edit these to change what a bare ./AH_batch.sh covers, the same
# way polly's main_batch.cpp runs vector works: comment names in and out rather
# than retyping paths.
#
# BATCH_ROOT is where polly writes its sweeps. BATCHES names which to do, and
# left EMPTY means everything under the root. Directories given as arguments
# override both, and each can be a batch dir, a tree of them, or a single run.
# ---------------------------------------------------------------------------
BATCH_ROOT="$SCRIPT_DIR/../polly/batch"

BATCHES=(
    twist/test-anti
)

RESUME=0
DRYRUN=0
roots=()

for arg in "$@"; do
    case "$arg" in
        --resume)  RESUME=1 ;;
        --dry-run) DRYRUN=1 ;;
        -h|--help) sed -n '2,/^$/p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
        -*)        echo "Error: unknown option $arg"; exit 1 ;;
        *)         roots+=( "$arg" ) ;;
    esac
done

if (( ${#roots[@]} == 0 )); then
    if (( ${#BATCHES[@]} == 0 )); then
        roots=( "$BATCH_ROOT" )
    else
        for b in "${BATCHES[@]}"; do roots+=( "$BATCH_ROOT/$b" ); done
    fi
fi

if [[ ! -f "$BINARY" ]]; then
    echo "Error: binary not found at $BINARY - run make first"
    exit 1
fi

# ---------------------------------------------------------------------------
# collect every run directory under every root, in a deterministic order.
#
# labels are relative to the root's PARENT, not the root, so the batch name is
# always in them however the script was invoked: passing polly/batch and
# passing polly/batch/paper-sph both label the run paper-sph/rho3-00. relative
# to the root itself it would have been bare rho3-00 in the second case, which
# collides with the rho3-00 of every other batch in a 37 run log
# ---------------------------------------------------------------------------
runs=()
labels=()

missing=()

for root in "${roots[@]}"; do
    # a batch that has been renamed or not run yet should not abort the others,
    # so warn and carry on. it is reported again in the summary so a typo in
    # the list above cannot pass unnoticed
    if [[ ! -d "$root" ]]; then
        echo "Warning: directory not found, skipping: $root"
        missing+=( "$root" )
        continue
    fi
    root="$(cd "$root" && pwd)"

    parent="$(dirname "$root")"

    found=0
    while IFS= read -r line; do
        runs+=( "$line" )
        labels+=( "${line#$parent/}" )
        found=$(( found + 1 ))
    done < <(find "$root" -type f -name params.dat -exec dirname {} \; | sort)

    if (( found == 0 )); then
        echo "Warning: no run directories (no params.dat) under $root"
    fi
done

if (( ${#runs[@]} == 0 )); then
    echo "Error: nothing to run"
    exit 1
fi

echo "Roots      : $(( ${#roots[@]} - ${#missing[@]} )) of ${#roots[@]}"
echo "Runs found : ${#runs[@]}"
echo ""

if (( DRYRUN )); then
    for i in "${!runs[@]}"; do
        tag=""
        if (( RESUME )) && [[ -f "${runs[$i]}/output.txt" ]]; then tag="   [would skip, has output.txt]"; fi
        echo "  ${labels[$i]}$tag"
    done
    echo ""
    echo "Dry run, nothing executed."
    exit 0
fi

failed=()
skipped=()
t_start=$SECONDS

for i in "${!runs[@]}"; do
    subdir="${runs[$i]}"
    name="${labels[$i]}"

    if (( RESUME )) && [[ -f "$subdir/output.txt" ]]; then
        echo "=== $name : already has output.txt, skipping ==="
        echo ""
        skipped+=( "$name" )
        continue
    fi

    echo "=== $name   [$(( i + 1 ))/${#runs[@]}] ==="
    t_run=$SECONDS

    # 2>&1 so a loader error lands in output.txt rather than only on the terminal,
    # and PIPESTATUS because tee would otherwise swallow the exit code
    "$BINARY" "$subdir" --batch 2>&1 | tee "$subdir/output.txt"
    status=${PIPESTATUS[0]}

    mins=$(( (SECONDS - t_run) / 60 ))
    secs=$(( (SECONDS - t_run) % 60 ))

    if (( status != 0 )); then
        echo "--- $name FAILED (exit $status) after ${mins}m ${secs}s"
        failed+=( "$name" )
    else
        echo "--- $name done in ${mins}m ${secs}s"
    fi
    echo ""
done

total_m=$(( (SECONDS - t_start) / 60 ))
total_s=$(( (SECONDS - t_start) % 60 ))

echo "All runs complete in ${total_m}m ${total_s}s."
echo "Ran     : $(( ${#runs[@]} - ${#skipped[@]} )) of ${#runs[@]}"

if (( ${#skipped[@]} )); then
    echo "Skipped : ${#skipped[@]}"
    for n in "${skipped[@]}"; do echo "        : $n"; done
fi

if (( ${#missing[@]} )); then
    echo "Missing : ${#missing[@]} directories in the batch list"
    for n in "${missing[@]}"; do echo "        : $n"; done
fi

if (( ${#failed[@]} )); then
    echo "Failed  : ${#failed[@]}"
    for n in "${failed[@]}"; do echo "        : $n"; done
    exit 1
fi
