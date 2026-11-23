#!/bin/bash
# 217-assay state: zero-shot ProteinGym prediction, then the supervised refit benchmark (cached folds of unmerged assays reused)
source /home/agr18/miniconda3/etc/profile.d/conda.sh
conda activate structman_mickey
LIB=/home/agr18/venvs/structguy_legacy_lib
export PYTHONPATH=$LIB
MODEL=/wibicomfs/STBS/alex/StructGuy_evaluation/datasets/Goldstandard/Output/goldstandard_strict_v5_2_df_legacy/StructGuy_trained_on_goldstandard_strict_v5_2_df_legacy_ot.dump
cd /wibicomfs/STBS/alex/StructGuy_evaluation/datasets/proteingym_substitutions_for_structguy
nice python $LIB/bin/structguy predict -i /wibicomfs/STBS/alex/StructGuy_evaluation/datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217/proteingym_substitutions_legacy_217.structguy_project.conf -n 64 --verbosity 3 -m $MODEL --gpu 1 > /wibicomfs/STBS/alex/StructGuy_evaluation/datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217/predict.log 2>&1 < /dev/null
echo "PREDICT EXIT CODE: $?"
cd /wibicomfs/STBS/alex/StructGuy_evaluation/benchmarks/supervised/refit_cv_splits/goldstandard_strict_v5_2_df_legacy_ot
nice python supervised_benchmark_legacy_217.py $MODEL all > /wibicomfs/STBS/alex/StructGuy_evaluation/benchmarks/supervised/refit_cv_splits/goldstandard_strict_v5_2_df_legacy_ot/supervised_legacy_217.log 2>&1 < /dev/null
echo "SUPERVISED EXIT CODE: $?"
