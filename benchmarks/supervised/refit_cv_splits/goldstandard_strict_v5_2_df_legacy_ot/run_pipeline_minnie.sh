#!/bin/bash
# minnie worker of the supervised benchmark, then the collect once the mickey worker has also exited (or never started
# because all assays were claimed: then it starts, finds nothing to claim and exits)
D=/wibicomfs/STBS/alex/StructGuy_evaluation/benchmarks/supervised/refit_cv_splits/goldstandard_strict_v5_2_df_legacy_ot
bash $D/run_supervised_claim.sh
until grep -q "^EXIT CODE" $D/pipeline_mickey.log 2>/dev/null; do sleep 300; done
FINAL=1 bash $D/run_supervised_claim.sh
echo "ALL DONE $(date '+%F %T')"
