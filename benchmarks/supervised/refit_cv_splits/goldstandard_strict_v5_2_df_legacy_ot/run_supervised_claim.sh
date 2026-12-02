#!/bin/bash
# Supervised refit benchmark of the legacy production model on the 217 assays, refit with gamma 0, min_child_weight <= 5,
# at most 1000 rounds (legacy a249dcb, a147130), targets on the booster's prediction scale (legacy 4450c35) and the
# predict fix c5a194e. The run with raw targets is in before_pooled_fix/. Claim mode: start this on each GPU
# server (one StructGuy job per machine), then once all assays are claimed and done run it with FINAL=1 to collect.
source /home/agr18/miniconda3/etc/profile.d/conda.sh
conda activate structman_mickey
LIB=/home/agr18/venvs/structguy_legacy_lib
export PYTHONPATH=$LIB
D=/wibicomfs/STBS/alex/StructGuy_evaluation/benchmarks/supervised/refit_cv_splits/goldstandard_strict_v5_2_df_legacy_ot
MODEL=/wibicomfs/STBS/alex/StructGuy_evaluation/datasets/Goldstandard/Output/goldstandard_strict_v5_2_df_legacy/StructGuy_trained_on_goldstandard_strict_v5_2_df_legacy_ot.dump
H=$(hostname -s)
md5sum $LIB/structguy/learn.py $LIB/structguy/sampleSpace.py $D/supervised_benchmark_legacy_217.py
cd $D
if [ "$FINAL" = "1" ]; then
    echo "collect $(date '+%F %T')"
    nice python supervised_benchmark_legacy_217.py $MODEL all > $D/supervised_legacy_217_final.log 2>&1 < /dev/null
else
    echo "worker $H $(date '+%F %T')"
    SUPERVISED_CLAIM=1 nice python supervised_benchmark_legacy_217.py $MODEL all > $D/supervised_legacy_217_$H.log 2>&1 < /dev/null
fi
echo "EXIT CODE: $? $(date '+%F %T')"
