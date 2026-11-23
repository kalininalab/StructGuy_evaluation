#!/bin/bash
source /home/agr18/miniconda3/etc/profile.d/conda.sh
conda activate structman_minnie
source /home/agr18/venvs/structguy_legacy/bin/activate
cd /wibicomfs/STBS/alex/StructGuy_evaluation/datasets/Goldstandard
echo "structguy: $(which structguy)"; python -c "import structguy; print(structguy.__file__)"
nice structguy generate_features -i Output/goldstandard_strict_v5_2_df_legacy/goldstandard_strict_v5_2_df_legacy.structguy_project.conf -n 100 --verbosity 3
echo "EXIT CODE: $?"
