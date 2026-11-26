#!/bin/bash
# Ablation study and LASSO baseline of release legacy-oct12-v1, on mickey, one job after the other (a second StructGuy
# job on the same machine would stop this one's Ray). Same calls as the earlier study on goldstandard_strict_v5_df:
#   XGBoost (call of the release model, run_build_model.sh) with --ablation (only evolutionary and amino acid
#   property features) and --no_evo (no evolutionary features);
#   LASSO (build_lasso) with all features, --ablation and --no_evo, each with the DataSAIL and a --random_split CV;
# then all models predict the 217 ProteinGym assays. The filters act while parsing the feature table: with --overwrite
# (as in the earlier study) every run parses the unprocessed StructGuy feature table of the release
# (path_to_features_file) with its filter, processes it like the feature generation and writes its processed tables
# into this folder.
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

cd $E/Goldstandard
for flag in ablation no_evo; do
    echo "build_model --$flag $(date '+%F %T')"
    $SG build_model -i $GC --nocv --nohpo --gpu 1 --extmem --vram 0.7 --slice_by_slice --hp ../../configs_and_parameters/hp_for_ptt_xgb.conf --verbosity 3 --overwrite --$flag > $GA/build_model_$flag.log 2>&1 < /dev/null
    echo "EXIT CODE build_model --$flag: $? $(date '+%F %T')"
    cp $GA/hyperparameters.conf $GA/hyperparameters_ot_$flag.conf 2>/dev/null
    cp $GA/${D}_filtered_features.tsv $GA/${D}_ot_${flag}_filtered_features.tsv 2>/dev/null
done
for split in "" "--random_split"; do
    for flag in "" "--ablation" "--no_evo"; do
        name="lasso${flag/--/_}${split/--/_}"
        echo "build_lasso $flag $split $(date '+%F %T')"
        $SG build_lasso -i $GC -n 120 --verbosity 3 --overwrite $flag $split > $GA/build_$name.log 2>&1 < /dev/null
        echo "EXIT CODE build_lasso $flag $split: $? $(date '+%F %T')"
    done
done

cd $E/proteingym_substitutions_for_structguy
for m in $GA/StructGuy_trained_on_${D}_ot_ablated.dump $GA/StructGuy_trained_on_${D}_ot_no_evo.dump; do
    n=$(basename $m .dump)
    echo "predict $n $(date '+%F %T')"
    $SG predict -i $PC -n 64 --verbosity 3 -m $m --gpu 1 > $PA/predict_$n.log 2>&1 < /dev/null
    echo "EXIT CODE predict $n: $? $(date '+%F %T')"
    cp $PA/protein_wise_results.tsv $PA/protein_wise_results_$n.tsv 2>/dev/null
done
for m in $GA/StructGuy_LASSO_trained_on_${D}*.dump; do
    n=$(basename $m .dump)
    echo "predict_lasso $n $(date '+%F %T')"
    $SG predict_lasso -i $PC -n 64 --verbosity 3 -m $m > $PA/predict_$n.log 2>&1 < /dev/null
    echo "EXIT CODE predict_lasso $n: $? $(date '+%F %T')"
    grep -h "Protein-wise mean Spearman" $(ls -t $PA/main_log_*.log | head -n 1) | tail -n 1
done
echo "ALL DONE $(date '+%F %T')"
