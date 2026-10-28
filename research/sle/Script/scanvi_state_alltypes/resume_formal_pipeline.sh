#!/usr/bin/env bash
# Run only after a failed/stopped pipeline. run.sh enforces a single root lock.
set -euo pipefail
cd /data/zyfeng/State/Script/scanvi_state_alltypes
export GPU_ID=${GPU_ID:-7}
export STAGE=all
export MICRO_BATCH=8 REF_BATCH=512 MAX_REFERENCE_RAM_GIB=200 REFERENCE_LOAD=auto
export STATE_PRELOAD_LATENT=1 STATE_LATENT_MAX_GIB=16
exec bash run.sh
