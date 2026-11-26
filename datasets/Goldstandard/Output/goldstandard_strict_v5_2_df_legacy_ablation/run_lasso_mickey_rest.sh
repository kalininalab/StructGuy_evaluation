#!/bin/bash
# Rest of run_ablation_and_lasso.sh on mickey, after the three --random_split LASSO fits moved to pluto
# (run_lasso_pluto.sh): waits for the running LASSO fit with all features (DataSAIL), fits --ablation and --no_evo
# (DataSAIL), waits for the models of pluto and predicts the 217 ProteinGym assays with all models.
#   run_lasso_mickey_rest.sh <PID of the running build_lasso>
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

while ps -p $1 > /dev/null; do sleep 60; done
if [ -f $GA/StructGuy_LASSO_trained_on_${D}.dump ]; then r=model; else r="NO MODEL"; fi
echo "END build_lasso  (PID $1): $r $(date '+%F %T')"

cd $E/Goldstandard
for flag in "--ablation" "--no_evo"; do
    name="lasso${flag/--/_}"
    echo "build_lasso $flag $(date '+%F %T')"
    $SG build_lasso -i $GC -n 120 --verbosity 3 --overwrite $flag > $GA/build_$name.log 2>&1 < /dev/null
    echo "EXIT CODE build_lasso $flag: $? $(date '+%F %T')"
done

cd $E/proteingym_substitutions_for_structguy
for m in $GA/StructGuy_trained_on_${D}_ot_ablated.dump $GA/StructGuy_trained_on_${D}_ot_no_evo.dump; do
    n=$(basename $m .dump)
    echo "predict $n $(date '+%F %T')"
    $SG predict -i $PC -n 64 --verbosity 3 -m $m --gpu 1 > $PA/predict_$n.log 2>&1 < /dev/null
    echo "EXIT CODE predict $n: $? $(date '+%F %T')"
    cp $PA/protein_wise_results.tsv $PA/protein_wise_results_$n.tsv 2>/dev/null
done
echo "waiting for pluto $(date '+%F %T')"
until grep -q "PLUTO DONE" $GA/pipeline_pluto.log 2>/dev/null; do sleep 120; done
for m in $GA/StructGuy_LASSO_trained_on_${D}*.dump; do
    n=$(basename $m .dump)
    echo "predict_lasso $n $(date '+%F %T')"
    $SG predict_lasso -i $PC -n 64 --verbosity 3 -m $m > $PA/predict_$n.log 2>&1 < /dev/null
    echo "EXIT CODE predict_lasso $n: $? $(date '+%F %T')"
    grep -h "Protein-wise mean Spearman" $(ls -t $PA/main_log_*.log | head -n 1) | tail -n 1
done
echo "ALL DONE $(date '+%F %T')"
