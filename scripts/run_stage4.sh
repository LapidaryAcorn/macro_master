#!/usr/bin/env bash
# DECISIONS Sec 37: stage 4, one process. Resumable: rerun after a power-off;
# finished steps are skipped, calibrations and S2 continue from their .jsonl logs.
#   bash scripts/run_stage4.sh A       S0 -> S1, S2 (A) -> check at S0's parameters: X_US, X_PL (Sec 37.8, 37.10)
#   bash scripts/run_stage4.sh C       S1_C, S2_C; S3: Poland recalibrated (A)
#   bash scripts/run_stage4.sh S0b     S0 on 160 a-points
# s4_check.py ends the queue when a target, a market or the A-vs-C rule fails.
# S0 of Sec 37.7 (old targets) stays in S0.*; the new one is S0t2.*
set -eu
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONIOENCODING=utf-8
O=output/twoasset; T=$O/targets_s4.json; L=logs/stage4.log; mkdir -p logs
US=output/qchain/chain_usa_n9; PL=output/qchain/chain_c_n9
say() { echo "$* $(date)" >> $L; }
save() { git add $O/*.json $O/*.jsonl $O/*.npz; git commit -q -m "Sec 37 stage 4: $1

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>" -- $O && git push -q || say "push failed"; }
cal() {  # name chain na labour start...
    local n=$1 c=$2 na=$3 l=$4; shift 4
    [ -e $O/cal_$n.json ] || { say "cal $n"; python -u hank_step2/s3_calibrate.py --chain $c --na $na --labour $l --robust --targets $T \
        --out $O/cal_$n --start "$@" >> logs/cal_$n.log 2>&1; save "calibration $n"; }
}
own() {  # calibration name, output name, options
    [ -e $O/$2.json ] || { say "own $2"; python -u hank_step2/s4_run.py own --cal $O/cal_$1.json ${3:-} --out $O/$2 >> logs/$2.log 2>&1; save "$2"; }
}
swap() {  # base, output, chain (Poland by default), options
    [ -e $O/$2.json ] || { say "swap $2"; python -u hank_step2/s4_run.py swap --base $O/$1 --chain ${3:-$PL} ${4:-} --out $O/$2 >> logs/$2.log 2>&1; save "$2"; }
}
chk() { say "check $*"; python -u hank_step2/s4_check.py "$@" >> logs/s4_check.log 2>&1 || { say "STOP: $* (logs/s4_check.log)"; exit 3; }; }
trap 'r=$?; [ $r = 0 ] || say "ENDED code $r"' EXIT
A="0.01366 0.03539 0.3783 0.01609 0.74"     # start = an evaluation of cal_S0.jsonl: rho kappa0 kappa2 wedge vchi
C="0.01366 0.0585 0.3412 0.01655"
main() {   # parsed whole before it runs, so that editing this file cannot disturb a running queue
case $1 in
A)
    cal S0t2 kmv 80 ind $A; own S0t2 S0t2; chk own S0t2
    cal S1_A $US 80 ind $A; own S1_A S1; chk own S1
    swap S1 S2; chk swap S2; chk verdict S1 S2
    swap S0t2 X_US $US; chk swap X_US; swap S0t2 X_PL; chk swap X_PL; chk verdict X_US X_PL ;;
C)
    cal S1_C $US 80 union $C; own S1_C S1_C; chk own S1_C
    swap S1_C S2_C; chk swap S2_C; chk verdict S1_C S2_C; chk compare ;;
S3) # user, Sec 37.14: runs although A and C disagree
    cal S3_A $PL 80 ind $A; own S3_A S3; chk own S3 ;;
D) # Sec 37.14: decompositions (general equilibrium only), then stage 5
    Q=output/qchain/chain; G=--ge-only
    swap S1 D_z1 ${Q}_us_z1pl_n9 $G; chk swap D_z1; swap S1 D_z2 ${Q}_us_z2pl_n9 $G; chk swap D_z2
    swap S0t2 X_KMV9 ${Q}_kmvproc_n9 $G; chk swap X_KMV9 ;;
R) own S1_A S1_n13 "--chain ${Q:=output/qchain/chain}_usa_n13"; chk swap S1_n13; swap S1_n13 S2_n13 ${Q}_c_n13 --ge-only; chk swap S2_n13
    own S1_A S1_na160 "--na 160"; chk swap S1_na160; swap S1_na160 S2_na160 $PL --ge-only; chk swap S2_na160 ;;
U) # Sec 37.16: uncertainty of S2 - S1. U_* on 40 a-points (derivatives), L_* on 80 (linearity)
    Q=output/qchain/chain_u; G=--ge-only
    [ -e ${Q}_plseed/z2_grid.txt ] || python -u scripts/qchain_uncertainty.py >> logs/qchain_uncertainty.log 2>&1
    own S1_A U_S1 "--na 40"; swap U_S1 U_S2 $PL $G; swap U_S1 U_plseed ${Q}_plseed $G
    for i in 0 1 2 3 4 5; do swap U_S1 U_pl$i ${Q}_pl${i}p $G; done
    for i in 0 1 2 3 4 5; do own S1_A U_S1us$i "--na 40 --chain ${Q}_us${i}p"; swap U_S1us$i U_S2us$i $PL $G; done
    read c i <<< "$(python hank_step2/s4_uncertainty.py pick | tr -d '\r')"; say "largest direction: $c $i"
    for s in p m; do
        if [ $c = pl ]; then swap S1 L_pl$i$s ${Q}_pl$i$s $G
        else own S1_A L_S1us$i$s "--chain ${Q}_us$i$s"; swap L_S1us$i$s L_S2us$i$s $PL $G; fi
    done
    for n in U_S1 U_S2 U_plseed U_pl{0..5} U_S1us{0..5} U_S2us{0..5} $(cd $O; ls L_*.json | sed 's/.json//'); do chk swap $n; done
    python hank_step2/s4_uncertainty.py report > logs/uncertainty_report.log 2>&1 || say "LINEARITY > 25% or error: logs/uncertainty_report.log"
    git add output/uncertainty output/qchain; git commit -q -m "Sec 37.16: uncertainty of S2 - S1

Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>" && git push -q || say "push failed" ;;
V) # Sec 37.20: stage 5, short version
    swap S1 S2_d output/qchain/chain_d_n9; chk swap S2_d; chk verdict S1 S2_d
    swap S1 S2_a output/qchain/chain_a_n9; chk swap S2_a; chk verdict S1 S2_a
    own S0t2 S0_na160 "--na 160"; chk swap S0_na160
    own S1_A S1_w1 "--omega 1"; chk swap S1_w1; swap S1_w1 S2_w1 $PL --ge-only; chk swap S2_w1
    own S1_A S1_w01 "--omega 0.1"; chk swap S1_w01; swap S1_w01 S2_w01 $PL --ge-only; chk swap S2_w01 ;;
S0b) # never run: a new calibration on 160 points; replaced by S0_na160 in V (Sec 37.20)
    cal S0t2_na160 kmv 160 ind $A; own S0t2_na160 S0t2_na160; chk own S0t2_na160 ;;
esac
say "DONE $1"
}
main "$1"; exit
