#!/bin/bash
source /home/agr18/miniconda3/etc/profile.d/conda.sh
conda activate structman_dev
cd /wibicomfs/STBS/alex/StructGuy_evaluation/datasets/ProteinGym_ClinVar
nice structman -i pg_clinvar.fasta -n 120 --verbosity 3 --fetch_alignments --mode deep --local_features 20
echo "EXIT CODE $?"
