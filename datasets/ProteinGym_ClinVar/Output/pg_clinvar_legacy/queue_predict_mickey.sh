#!/bin/bash
# ClinVar predict + evaluation of the legacy production model, queued on mickey behind the supervised benchmark worker
# (one StructGuy job per machine: structman_mickey's ray_init runs a machine-wide 'ray stop --force'; pluto had a
# structman_dev build_model running when the features were done on 2026-12-01)
until grep -q "^EXIT CODE" /wibicomfs/STBS/alex/StructGuy_evaluation/benchmarks/supervised/refit_cv_splits/goldstandard_strict_v5_2_df_legacy_ot/pipeline_mickey.log; do sleep 300; done
while ps -u agr18 -o args= | grep -q "[b]in/structguy \|[s]upervised_benchmark"; do echo "StructGuy job running $(date '+%F %T')"; sleep 300; done
until [ "$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits | head -1)" -ge 8000 ]; do echo "GPU busy $(date '+%F %T')"; sleep 300; done
echo "predict $(date '+%F %T')"
bash /wibicomfs/STBS/alex/StructGuy_evaluation/datasets/ProteinGym_ClinVar/Output/pg_clinvar_legacy/run_predict.sh
echo "evaluate $(date '+%F %T')"
source /home/agr18/miniconda3/etc/profile.d/conda.sh
conda activate structman_mickey
export PYTHONPATH=/home/agr18/venvs/structguy_legacy_lib
P=/wibicomfs/STBS/alex/StructGuy_evaluation/datasets/ProteinGym_ClinVar/Output/pg_clinvar_legacy/predictions_by_goldstandard_strict_v5_2_df_legacy_ot.tsv
nice python /wibicomfs/STBS/alex/StructGuy_evaluation/datasets/ProteinGym_ClinVar/Output/pg_clinvar_legacy/evaluate_clinvar_legacy.py $P
echo "ALL DONE $(date '+%F %T')"
