#!/bin/bash
# --overwrite: parses the feature table (path_to_features_file) and writes the processed table. GPU steps: conda python of structman_mickey (its cupy finds the CUDA headers), legacy StructGuy via PYTHONPATH
source /home/agr18/miniconda3/etc/profile.d/conda.sh
conda activate structman_mickey
LIB=/home/agr18/venvs/structguy_legacy_lib
export PYTHONPATH=$LIB
python -c "import structguy; print(structguy.__file__)"
cd /wibicomfs/STBS/alex/StructGuy_evaluation/datasets/proteingym_substitutions_for_structguy
nice python $LIB/bin/structguy predict -i Output/proteingym_substitutions_legacy/proteingym_substitutions_legacy.structguy_project.conf -n 64 --verbosity 3 -m ../Goldstandard/Output/goldstandard_strict_v5_2_df_legacy/StructGuy_trained_on_goldstandard_strict_v5_2_df_legacy_ot.dump --gpu 1 --overwrite
echo "EXIT CODE: $?"
