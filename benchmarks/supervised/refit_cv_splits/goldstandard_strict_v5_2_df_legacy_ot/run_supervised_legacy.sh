#!/bin/bash
source /home/agr18/miniconda3/etc/profile.d/conda.sh
conda activate structman_mickey
LIB=/home/agr18/venvs/structguy_legacy_lib
export PYTHONPATH=$LIB
python -c "import structguy; print(structguy.__file__)"
cd /wibicomfs/STBS/alex/StructGuy_evaluation/benchmarks/supervised/refit_cv_splits/goldstandard_strict_v5_2_df_legacy_ot
nice python supervised_benchmark_legacy.py /wibicomfs/STBS/alex/StructGuy_evaluation/datasets/Goldstandard/Output/goldstandard_strict_v5_2_df_legacy/StructGuy_trained_on_goldstandard_strict_v5_2_df_legacy_ot.dump all
echo "EXIT CODE: $?"
