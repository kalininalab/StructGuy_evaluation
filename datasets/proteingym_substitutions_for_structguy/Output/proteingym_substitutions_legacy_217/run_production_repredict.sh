#!/bin/bash
# Official zero-shot re-predict of the production model (structural MSA, slice fix) with the predict fix c5a194e (a
# category the model was not trained with becomes a missing value); the processed 217-assay table is unchanged, so only
# the 217 predict, the comparison and the reenact evaluation run. The Nov 27 outputs: before_unseen_category_fix/.
source /home/agr18/miniconda3/etc/profile.d/conda.sh
conda activate structman_mickey
LIB=/home/agr18/venvs/structguy_legacy_lib
export PYTHONPATH=$LIB
P=/wibicomfs/STBS/alex/StructGuy_evaluation/datasets/proteingym_substitutions_for_structguy/Output
PN=$P/proteingym_substitutions_legacy_217
MODEL=/wibicomfs/STBS/alex/StructGuy_evaluation/datasets/Goldstandard/Output/goldstandard_strict_v5_2_df_legacy/StructGuy_trained_on_goldstandard_strict_v5_2_df_legacy_ot.dump
md5sum $LIB/structguy/sampleSpace.py
echo "predict 217 $(date '+%F %T')"
cd $P/..
nice python $LIB/bin/structguy predict -i $PN/proteingym_substitutions_legacy_217.structguy_project.conf -n 64 --verbosity 3 -m $MODEL --gpu 1 > $PN/predict.log 2>&1 < /dev/null
echo "EXIT CODE predict 217: $? $(date '+%F %T')"
cd $PN
nice python compare_legacy217_vs_current.py > compare_legacy217.log 2>&1 < /dev/null; echo "EXIT CODE compare: $?"
cd /wibicomfs/STBS/alex/StructGuy_evaluation_release_legacy/benchmarks/legacy_oct12/reenact
nice python evaluate_reenact.py --proteingym $PN/predictions_by_goldstandard_strict_v5_2_df_legacy_ot.tsv 2>&1 | grep -v Warning | tail -4
echo "DONE $(date '+%F %T')"
