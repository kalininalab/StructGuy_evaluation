#!/bin/bash
# StructMAn 3.0.0 writes, for some RefSeq inputs with identical sequences (149 ProteinGym ClinVar proteins), the ID of
# another input entry into the 'Primary Protein ID' column (column 2) of the features table. StructGuy then attaches the
# features to the wrong protein. This copies the input ID (column 1) into column 2, for every data row.
# The sequences file used with the fixed table is a plain copy of pg_clinvar.protein_sequences.fasta
# (pg_clinvar_protein_sequences_fixed_ids.fasta), referenced by pg_clinvar_legacy.structguy_project.conf.
D=/wibicomfs/STBS/alex/StructGuy_evaluation/datasets/ProteinGym_ClinVar/Output
F=$D/pg_clinvar/pg_clinvar_deep.features.tsv
L=$D/pg_clinvar_legacy
nice awk 'BEGIN{FS=OFS="\t"} NR>1 && $1!=$2 {$2=$1} {print}' $F > $L/pg_clinvar_deep_features_fixed_ids.tsv
cp $D/pg_clinvar/pg_clinvar.protein_sequences.fasta $L/pg_clinvar_protein_sequences_fixed_ids.fasta
