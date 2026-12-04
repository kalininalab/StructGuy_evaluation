#!/bin/bash
# LASSO without the interaction features (--no_interaction, structguy 113f2d1), as the other LASSO fits of
# run_ablation_and_lasso.sh. The two fits run in parallel on two machines, each in its own output folder (every fit
# with --overwrite rewrites the processed feature tables of its output folder):
#   run_lasso_no_interaction.sh fit_datasail   (pluto)
#   run_lasso_no_interaction.sh fit_random     (mickey; then waits for pluto and predicts the 217 ProteinGym assays
#                                               with both models)
# The models and fit logs are copied into this folder.
source /home/agr18/miniconda3/etc/profile.d/conda.sh
conda activate structman_mickey
LIB=/home/agr18/venvs/structguy_legacy_lib
export PYTHONPATH=$LIB
E=/wibicomfs/STBS/alex/StructGuy_evaluation/datasets
GA=$E/Goldstandard/Output/goldstandard_strict_v5_2_df_legacy_ablation
PA=$E/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217_ablation
PC=$PA/proteingym_substitutions_legacy_217_ablation.structguy_project.conf
SG="nice python $LIB/bin/structguy"
D=goldstandard_strict_v5_2_df_legacy
md5sum $LIB/structguy/baseline.py $LIB/structguy/featureGenerator.py $LIB/structguy/structguy_main.py

fit() {  # fit <split flag or ""> <folder name> <cores>
    W=$GA/$2
    mkdir -p $W
    GC=$W/goldstandard_strict_v5_2_df_legacy_ablation.structguy_project.conf
    sed -e "s#^outfolder = .*#outfolder = $W#" \
        -e "s#^path_to_processed_features_file = .*#path_to_processed_features_file = $W/${D}_structguy_features_processed.dump#" \
        -e "/^path_trained_model = /d" $GA/goldstandard_strict_v5_2_df_legacy_ablation.structguy_project.conf > $GC
    name="lasso_no_interaction${1/--/_}"
    cd $E/Goldstandard
    echo "build_lasso --no_interaction $1 ($(hostname -s)) $(date '+%F %T')"
    $SG build_lasso -i $GC -n $3 --verbosity 3 --overwrite --no_interaction $1 > $W/build_$name.log 2>&1 < /dev/null
    echo "EXIT CODE build_lasso --no_interaction $1: $? $(date '+%F %T')"
    cp $W/build_$name.log $GA/
    cp $W/StructGuy_LASSO_trained_on_${D}_no_interaction${1/--/_}.dump $GA/ && ls -l $GA/StructGuy_LASSO_trained_on_${D}_no_interaction${1/--/_}.dump
}

case $1 in
fit_datasail)
    fit "" lasso_no_interaction_datasail 240
    echo "DATASAIL FIT DONE $(date '+%F %T')"
    ;;
fit_random)
    fit --random_split lasso_no_interaction_random_split 120
    echo "waiting for the DataSAIL fit (pluto) $(date '+%F %T')"
    until grep -q "DATASAIL FIT DONE" $GA/pipeline_lasso_no_interaction_pluto.log 2>/dev/null; do sleep 120; done
    cd $E/proteingym_substitutions_for_structguy
    for m in $GA/StructGuy_LASSO_trained_on_${D}_no_interaction.dump $GA/StructGuy_LASSO_trained_on_${D}_no_interaction_random_split.dump; do
        [ -f $m ] || { echo "MISSING $m"; continue; }
        n=$(basename $m .dump)
        echo "predict_lasso $n $(date '+%F %T')"
        $SG predict_lasso -i $PC -n 64 --verbosity 3 -m $m > $PA/predict_$n.log 2>&1 < /dev/null
        echo "EXIT CODE predict_lasso $n: $? $(date '+%F %T')"
        grep -h "Protein-wise mean Spearman" $(ls -t $PA/main_log_*.log | head -n 1) | tail -n 1
    done
    echo "ALL DONE $(date '+%F %T')"
    ;;
esac
