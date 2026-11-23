#!/bin/bash
cd /wibicomfs/STBS/alex/StructGuy_evaluation/datasets/ProteinGym_ClinVar/Output/pg_clinvar_legacy/gemme_rerun/run
ls gemme_chunk_*.sh | xargs -P 48 -I{} sh -c 'docker run --rm --mount type=bind,source=/wibicomfs/STBS/alex/StructGuy_evaluation/datasets/ProteinGym_ClinVar/Output/pg_clinvar_legacy/gemme_rerun/run,target=/project elodielaine/gemme:gemme bash ./{} exit > {}.log 2>&1'
echo "EXIT CODE: $?"
