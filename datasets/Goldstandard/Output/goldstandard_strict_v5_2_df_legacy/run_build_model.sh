#!/bin/bash
# --overwrite: parses the feature table (path_to_features_file) and writes the processed table. GPU steps: conda python of structman_mickey (its cupy finds the CUDA headers), legacy StructGuy via PYTHONPATH
source /home/agr18/miniconda3/etc/profile.d/conda.sh
conda activate structman_mickey
LIB=/home/agr18/venvs/structguy_legacy_lib
export PYTHONPATH=$LIB
python -c "import structguy; print(structguy.__file__)"
cd /wibicomfs/STBS/alex/StructGuy_evaluation/datasets/Goldstandard
nice python $LIB/bin/structguy build_model -i Output/goldstandard_strict_v5_2_df_legacy/goldstandard_strict_v5_2_df_legacy.structguy_project.conf --nocv --nohpo --gpu 1 --extmem --vram 0.7 --slice_by_slice --hp ../../configs_and_parameters/hp_for_ptt_xgb.conf --verbosity 3 --overwrite
echo "EXIT CODE: $?"
