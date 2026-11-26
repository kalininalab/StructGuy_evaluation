#!/bin/bash
# Part of the LASSO baseline of run_ablation_and_lasso.sh, moved to pluto: the three fits with --random_split, one after
# the other, in their own output folder (every fit with --overwrite rewrites the processed feature tables of its output
# folder). The models and logs are copied into this folder, where run_lasso_mickey_rest.sh predicts with them.
source /home/agr18/miniconda3/etc/profile.d/conda.sh
conda activate structman_mickey
LIB=/home/agr18/venvs/structguy_legacy_lib
export PYTHONPATH=$LIB
E=/wibicomfs/STBS/alex/StructGuy_evaluation/datasets
GA=$E/Goldstandard/Output/goldstandard_strict_v5_2_df_legacy_ablation
W=$GA/pluto_random_split
mkdir -p $W
GC=$W/goldstandard_strict_v5_2_df_legacy_ablation.structguy_project.conf
sed -e "s#^outfolder = .*#outfolder = $W#" \
    -e "s#^path_to_processed_features_file = .*#path_to_processed_features_file = $W/goldstandard_strict_v5_2_df_legacy_structguy_features_processed.dump#" \
    -e "/^path_trained_model = /d" $GA/goldstandard_strict_v5_2_df_legacy_ablation.structguy_project.conf > $GC
SG="nice python $LIB/bin/structguy"
D=goldstandard_strict_v5_2_df_legacy

cd $E/Goldstandard
for flag in "" "--ablation" "--no_evo"; do
    split=--random_split
    name="lasso${flag/--/_}${split/--/_}"
    echo "build_lasso $flag $split (pluto) $(date '+%F %T')"
    $SG build_lasso -i $GC -n 240 --verbosity 3 --overwrite $flag $split > $W/build_$name.log 2>&1 < /dev/null
    echo "EXIT CODE build_lasso $flag $split: $? $(date '+%F %T')"
    cp $W/build_$name.log $GA/
done
cp $W/StructGuy_LASSO_trained_on_${D}*_random_split.dump $GA/
ls -l $GA/StructGuy_LASSO_trained_on_${D}*_random_split.dump
echo "PLUTO DONE $(date '+%F %T')"
