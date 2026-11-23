#!/bin/bash
source /home/agr18/miniconda3/etc/profile.d/conda.sh
conda activate structman_minnie
source /home/agr18/venvs/structguy_legacy/bin/activate
python -c "import structguy; print(structguy.__file__)"
cd /wibicomfs/STBS/alex/StructGuy_evaluation/datasets/proteingym_substitutions_for_structguy
nice structguy generate_features -i Output/proteingym_substitutions_legacy/proteingym_substitutions_legacy.structguy_project.conf -n 100 --verbosity 3
echo "EXIT CODE: $?"
