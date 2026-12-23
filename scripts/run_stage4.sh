#!/usr/bin/env bash
# DECISIONS Sec 37: stage 4, one process. Resumable: rerun after a power-off;
# finished steps are skipped, calibrations and S2 continue from their .jsonl logs.
#   bash scripts/run_stage4.sh S0      KMV chain, 80 and 160 a-points (does not need 1b)
#   bash scripts/run_stage4.sh S1      USA: calibration and IRF, versions A and C
#   bash scripts/run_stage4.sh S2      Poland (c) with S1's parameters, A and C; then S3 (A)
set -eu
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONIOENCODING=utf-8
O=output/twoasset; T=$O/kmv_fd_dense.json; L=logs/stage4.log; mkdir -p logs
US=output/qchain/chain_usa_n9; PL=output/qchain/chain_c_n9
say() { echo "$* $(date)" >> $L; }
save() { git add $O/*.json $O/*.jsonl $O/*.npz; git commit -q -m "Sec 37 stage 4: $1

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>" -- $O && git push -q || say "push failed"; }
cal() {  # name chain na labour start...
    local n=$1 c=$2 na=$3 l=$4; shift 4
    [ -e $O/cal_$n.json ] || { say "cal $n"; python -u hank_step2/s3_calibrate.py --chain $c --na $na --labour $l --robust --targets $T \
        --out $O/cal_$n --start "$@" >> logs/cal_$n.log 2>&1; save "calibration $n"; }
}
own() {  # calibration name, output name
    [ -e $O/$2.json ] || { say "own $2"; python -u hank_step2/s4_run.py own --cal $O/cal_$1.json --out $O/$2 >> logs/$2.log 2>&1; save "$2"; }
}
swap() {  # base, output
    [ -e $O/$2.json ] || { say "swap $2"; python -u hank_step2/s4_run.py swap --base $O/$1 --chain $PL --out $O/$2 >> logs/$2.log 2>&1; save "$2"; }
}
A="0.01366 0.0585 0.3412 0.01655 0.775"     # start = S0 on 40 a-points (cal_kmv_robust), rho kappa0 kappa2 wedge vchi
C="0.01366 0.0585 0.3412 0.01655"
case $1 in
S0) cal S0 kmv 80 ind $A; own S0 S0; cal S0_na160 kmv 160 ind $A; own S0_na160 S0_na160 ;;
S1) cal S1_A $US 80 ind $A; own S1_A S1; cal S1_C $US 80 union $C; own S1_C S1_C ;;
S2) swap S1 S2; swap S1_C S2_C; cal S3_A $PL 80 ind $A; own S3_A S3 ;;
esac
say "DONE $1"
