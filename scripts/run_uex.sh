#!/usr/bin/env bash
# DECISIONS Sec 35 (1b): USA = KMV's targets with the P2 method (variant uex),
# starts 1-4. LANES=1 (default) or 2 processes. Resumable: after a power-off
# just run this script again -- every start replays its evaluation cache
# (output/usa_exact/cache/deNN.jsonl) and continues; finished starts are skipped.
# Each finished start, and the cache every 10 min, is committed and pushed.
set -u
cd "$(dirname "$0")/.."
LANES=${LANES:-1}
L=logs/uex.log
mkdir -p logs output/usa_exact/cache
echo "start uex lanes=$LANES $(date)" >> $L
RD=output/usa_exact/runs

commit_new() {
    for f in $RD/de*.json; do
        [ -e "$f" ] || continue
        if ! git ls-files --error-unmatch "$f" > /dev/null 2>&1; then
            n=$(basename "$f" .json)
            git add "$f" output/usa_exact/cache && git commit -q -m "Sec 35 1b: uex start $n finished

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>" && echo "committed $n $(date)" >> $L
            git push -q >> $L 2>&1 || echo "push failed $(date)" >> $L
        fi
    done
}

checkpoint() {
    git add output/usa_exact/cache > /dev/null 2>&1
    if ! git diff --cached --quiet -- output/usa_exact/cache; then
        git commit -q -m "Sec 35 1b: uex evaluation cache checkpoint

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>" -- output/usa_exact/cache && git push -q >> $L 2>&1
    fi
}

if [ "$LANES" = "2" ]; then
    python -u scripts/pol_v4.py start --variant uex --ids 1,3 --workers 1 --resume > logs/uex_lane1.log 2>&1 &
    P1=$!
    python -u scripts/pol_v4.py start --variant uex --ids 2,4 --workers 1 --resume > logs/uex_lane2.log 2>&1 &
    P2=$!
else
    python -u scripts/pol_v4.py start --variant uex --ids 1,2,3,4 --workers 1 --resume > logs/uex_lane1.log 2>&1 &
    P1=$!
    P2=$P1
fi
i=0
while kill -0 $P1 2>/dev/null || kill -0 $P2 2>/dev/null; do
    commit_new
    i=$((i + 1))
    [ $((i % 5)) -eq 0 ] && checkpoint
    sleep 120
done
commit_new
checkpoint
python -u scripts/pol_v4.py finalize --variant uex > logs/uex_finalize.log 2>&1
echo "DONE_uex rc=$? $(date)" >> $L
