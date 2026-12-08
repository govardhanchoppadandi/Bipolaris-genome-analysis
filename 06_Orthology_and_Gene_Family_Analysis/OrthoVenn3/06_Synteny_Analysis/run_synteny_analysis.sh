#!/usr/bin/env bash

set -euo pipefail

# Macrosynteny and microsynteny analysis
# Bipolaris sorokiniana: 29 genome assemblies
# Reference: Bipsor_ND90Pr_ref

BASE="/mnt/d/Bipolaris_genomes/Orthoven3"

TASK="50c893c4c1534328b9d5ae20c16bf832"

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

SCRIPTS="$HERE/Publication_Plotting"

OUT="$BASE/final_results/06_Collinearity_and_Synteny"

MODE="${1:-all}"

FLANK=10

case "$MODE" in
    all|macro|micro|all29|representative)
        ;;
    *)
        echo "Usage: $0 {all|macro|micro|all29|representative}"
        exit 1
        ;;
esac

test -d "$BASE/result/$TASK/format_gff"
test -d "$BASE/result/$TASK/mcscanx"

mkdir -p "$OUT/10_Logs"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export MPLBACKEND=Agg

cd "$BASE"

echo "Reference: Bipsor_ND90Pr_ref"
echo "Genome assemblies: 29"
echo "Microsynteny flank: $FLANK"
echo "Selected mode: $MODE"

# Reference-based macrosynteny and microsynteny

if [[ "$MODE" == "all" || "$MODE" == "macro" || "$MODE" == "micro" ]]
then
    nice -n 19 python3 -u \
        "$SCRIPTS/plot_synteny.py" \
        --mode "$MODE" \
        --flank "$FLANK" \
        2>&1 | tee "$OUT/10_Logs/synteny_plotting.log"
fi

# All 29 genomes linear macrosynteny

if [[ "$MODE" == "all" || "$MODE" == "all29" ]]
then
    nice -n 19 python3 -u \
        "$SCRIPTS/plot_all29_linear.py" \
        2>&1 | tee "$OUT/10_Logs/all29_linear.log"
fi

# Nine newly sequenced isolates plus reference

if [[ "$MODE" == "all" || "$MODE" == "representative" ]]
then
    nice -n 19 python3 -u \
        "$SCRIPTS/plot_representative_linear.py" \
        2>&1 | tee "$OUT/10_Logs/representative_linear.log"
fi

echo "SYNTENY WORKFLOW COMPLETED"

