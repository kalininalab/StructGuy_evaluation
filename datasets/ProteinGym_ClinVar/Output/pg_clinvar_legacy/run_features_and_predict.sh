#!/bin/bash
# ClinVar legacy after the GEMME rerun: features (CPU), then predict (GPU) only if the features succeeded
L=/wibicomfs/STBS/alex/StructGuy_evaluation/datasets/ProteinGym_ClinVar/Output/pg_clinvar_legacy
bash $L/run_generate_features.sh > $L/generate_features.log 2>&1 < /dev/null
if grep -q "EXIT CODE: 0" $L/generate_features.log; then
    bash $L/run_predict.sh > $L/predict.log 2>&1 < /dev/null
fi
echo "PIPELINE DONE"
