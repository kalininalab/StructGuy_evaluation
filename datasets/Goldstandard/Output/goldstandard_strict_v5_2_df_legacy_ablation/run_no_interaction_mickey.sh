#!/bin/bash
# Ablation without the interaction features (--no_interaction, 113f2d1: the groups 'PPI contacts' and 'non-PPI
# contacts'), with the call of the other XGBoost ablation models (run_ablation_mickey.sh), then the prediction of the
# 217 ProteinGym assays.
source /home/agr18/miniconda3/etc/profile.d/conda.sh
conda activate structman_mickey
LIB=/home/agr18/venvs/structguy_legacy_lib
export PYTHONPATH=$LIB
E=/wibicomfs/STBS/alex/StructGuy_evaluation/datasets
GA=$E/Goldstandard/Output/goldstandard_strict_v5_2_df_legacy_ablation
PA=$E/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217_ablation
GC=$GA/goldstandard_strict_v5_2_df_legacy_ablation.structguy_project.conf
PC=$PA/proteingym_substitutions_legacy_217_ablation.structguy_project.conf
SG="nice python $LIB/bin/structguy"
D=goldstandard_strict_v5_2_df_legacy
md5sum $LIB/structguy/featureGenerator.py $LIB/structguy/structguy_main.py
flag=no_interaction
cd $E/Goldstandard
echo "build_model --$flag $(date '+%F %T')"
$SG build_model -i $GC --nocv --nohpo --gpu 1 --extmem --vram 0.7 --slice_by_slice --hp ../../configs_and_parameters/hp_for_ptt_xgb.conf --verbosity 3 --overwrite --$flag > $GA/build_model_$flag.log 2>&1 < /dev/null
echo "EXIT CODE build_model --$flag: $? $(date '+%F %T')"
cp $GA/hyperparameters.conf $GA/hyperparameters_ot_$flag.conf 2>/dev/null
cp $GA/${D}_filtered_features.tsv $GA/${D}_ot_${flag}_filtered_features.tsv 2>/dev/null
cd $E/proteingym_substitutions_for_structguy
m=$GA/StructGuy_trained_on_${D}_ot_$flag.dump
n=$(basename $m .dump)
echo "predict $n $(date '+%F %T')"
$SG predict -i $PC -n 64 --verbosity 3 -m $m --gpu 1 > $PA/predict_$n.log 2>&1 < /dev/null
echo "EXIT CODE predict $n: $? $(date '+%F %T')"
cp $PA/protein_wise_results.tsv $PA/protein_wise_results_$n.tsv 2>/dev/null
echo "DONE no_interaction $(date '+%F %T')"
