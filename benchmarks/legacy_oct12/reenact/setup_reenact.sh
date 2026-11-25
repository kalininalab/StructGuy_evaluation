#!/bin/bash
# Unpacks the files of the Zenodo record of legacy-oct12-v1 into a work folder and writes the StructGuy project
# configurations for them (one subfolder per dataset). Afterwards the training and the predictions of the release can
# be rerun without StructMAn and without the feature generation; see README.md, section *Legacy release*.
#
#   setup_reenact.sh <folder with the downloaded Zenodo files> <work folder>
set -euo pipefail

if [ $# -ne 2 ]; then
    echo "usage: $0 <zenodo folder> <work folder>" >&2
    exit 2
fi
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
zenodo=$(realpath "$1")
mkdir -p "$2"
work=$(realpath "$2")

gold=goldstandard_strict_v5_2_df_legacy
pg=proteingym_substitutions_legacy_217
cv=pg_clinvar_legacy
mkdir -p "$work/$gold" "$work/$pg" "$work/$cv"

# <file in the Zenodo record> <target subfolder>
files=(
    "StructGuy_trained_on_goldstandard_strict_v5_2_df_legacy_ot.dump ."
    "hp_legacy_oct12.conf ."
    "${gold}_structguy_features_processed.dump $gold"
    "${gold}_structguy_features_processed.tsv.gz $gold"
    "goldstandard_strict_v5_2_df_deep.protein_sequences.fasta $gold"
    "${pg}_structguy_features_processed.tsv.gz $pg"
    "${pg}.multi_savs.tsv.gz $pg"
    "${pg}.protein_sequences.fasta $pg"
    "${cv}_structguy_features_processed.tsv.gz $cv"
    "pg_clinvar_protein_sequences_fixed_ids.fasta $cv"
)
for entry in "${files[@]}"; do
    read -r name target <<< "$entry"
    src="$zenodo/$name"
    [ -f "$src" ] || { echo "missing in $zenodo: $name" >&2; exit 1; }
    if [[ "$name" == *.gz ]]; then
        out="$work/$target/${name%.gz}"
        echo "unpacking $name"
        gzip -dc "$src" > "$out"
    else
        out="$work/$target/$name"
        cp "$src" "$out"
    fi
done

echo "checking the md5 sums"
(cd "$work" && md5sum -c "$zenodo/md5sums.txt")

for template in "$here"/*.structguy_project.conf.template; do
    name=$(basename "$template" .template)
    dataset=${name%.structguy_project.conf}
    sed "s#@WORK@#$work#g" "$template" > "$work/$dataset/$name"
    echo "wrote $work/$dataset/$name"
done

# The supervised benchmark reads the ProteinGym tables from the folder of the release run in this repository
repo=$(cd "$here/../../.." && pwd)
pg_repo="$repo/datasets/proteingym_substitutions_for_structguy/Output/$pg"
for name in "${pg}_structguy_features_processed.tsv" "${pg}.multi_savs.tsv"; do
    ln -sfn "$work/$pg/$name" "$pg_repo/$name"
    echo "linked $pg_repo/$name"
done
