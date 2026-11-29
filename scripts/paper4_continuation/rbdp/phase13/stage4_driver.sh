#!/bin/bash
# Phase 13 Stage 4 driver: run the remaining configurations one after another, unattended.
# Waits for any running stage4.py, then runs each configuration (index into stage4.CONFIGS) with a worker count that
# fits in memory (B = 8 peaks near 8.5 GB per worker, B = 6 near 3.4 GB) and a per-configuration time cap;
# refreshes results/phase13/stage4_summary.md after each. Resume-safe (stage4.py skips finished tasks).
# Start detached:  nohup bash scripts/paper4_continuation/rbdp/phase13/stage4_driver.sh > /dev/null 2>&1 &
cd "$(dirname "$0")/../../../.." || exit 1
OUT=docs/paper4_continuation/rbdp/results/phase13/stage4_driver.log
S=scripts/paper4_continuation/rbdp/phase13
log() { echo "$(date '+%m-%d %H:%M:%S') $*" >> "$OUT"; }
while pgrep -f "phase13/stage4.py" > /dev/null; do sleep 60; done
log "start"
# config index : workers : hours, indices into stage4.CONFIGS =
#   0 (64,6,.1)  1 (128,8,.1)  2 (64,6,.05)  3 (128,8,.05)  4 (64,8,.1)  5 (128,6,.1)  6 (64,8,.05)  7 (128,6,.05)
# 2026-11-27 21:45 restart (modest speed-up): configs 1, 2, 5 done; 4 resumed with 2 workers.
# 2026-11-28 22:45 restart: config 3 hung after a lost pool worker; resumed to its original 01:36 cutoff.
for spec in 3:1:2.882; do
  IFS=: read -r c w h <<< "$spec"
  log "config $c workers $w hours $h"
  uv run --no-sync python -u $S/stage4.py --workers=$w --hours=$h --configs=$c >> "$OUT" 2>&1
  uv run --no-sync python $S/summarize_stage4.py > /dev/null 2>&1
  log "config $c done"
done
log "all configurations attempted"
