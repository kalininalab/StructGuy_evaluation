#!/bin/bash
# Starts the mickey worker of the supervised benchmark once the build_model run on mickey (PID 3408975, started
# 2026-11-29 11:53) has exited and no other StructGuy job runs there (one StructGuy job per machine)
while ps -p 3408975 > /dev/null || ps -u agr18 -o args= | grep -q "[b]in/structguy "; do sleep 300; done
until [ "$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits | head -1)" -ge 8000 ]; do echo "GPU busy $(date '+%F %T')"; sleep 300; done
bash /wibicomfs/STBS/alex/StructGuy_evaluation/benchmarks/supervised/refit_cv_splits/goldstandard_strict_v5_2_df_legacy_ot/run_supervised_claim.sh
