#!/bin/bash
# Zero-shot ProteinGym chain of the release model (after the structural-alignment MSA features were added): predict the
# 187 StructMAn proteins (writes the processed table), split it into the 217 assays, predict them and compare per assay.
# The supervised benchmark of run_predict_and_supervised.sh runs separately.
source /home/agr18/miniconda3/etc/profile.d/conda.sh
conda activate structman_mickey
P=/wibicomfs/STBS/alex/StructGuy_evaluation/datasets/proteingym_substitutions_for_structguy/Output
LIB=/home/agr18/venvs/structguy_legacy_lib
MODEL=/wibicomfs/STBS/alex/StructGuy_evaluation/datasets/Goldstandard/Output/goldstandard_strict_v5_2_df_legacy/StructGuy_trained_on_goldstandard_strict_v5_2_df_legacy_ot.dump
echo "predict 187 $(date '+%F %T')"
bash $P/proteingym_substitutions_legacy/run_predict.sh > $P/proteingym_substitutions_legacy/predict.log 2>&1 < /dev/null
grep "EXIT CODE" $P/proteingym_substitutions_legacy/predict.log
cd $P/proteingym_substitutions_legacy_217
echo "build 217 $(date '+%F %T')"
nice python build_217_assay_table.py > build_217_assay_table.log 2>&1 < /dev/null; echo "EXIT CODE build_217_assay_table: $?"
nice python build_217_assay_multi_savs.py > build_217_assay_multi_savs.log 2>&1 < /dev/null; echo "EXIT CODE build_217_assay_multi_savs: $?"
echo "predict 217 $(date '+%F %T')"
cd $P/..
PYTHONPATH=$LIB nice python $LIB/bin/structguy predict -i $P/proteingym_substitutions_legacy_217/proteingym_substitutions_legacy_217.structguy_project.conf -n 64 --verbosity 3 -m $MODEL --gpu 1 > $P/proteingym_substitutions_legacy_217/predict.log 2>&1 < /dev/null
echo "EXIT CODE predict 217: $?"
cd $P/proteingym_substitutions_legacy_217
nice python compare_legacy217_vs_current.py > compare_legacy217.log 2>&1 < /dev/null; echo "EXIT CODE compare: $?"
echo "ZERO-SHOT DONE $(date '+%F %T')"
