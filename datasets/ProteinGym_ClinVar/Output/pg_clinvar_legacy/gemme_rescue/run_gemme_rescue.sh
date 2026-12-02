#!/bin/bash
# The 21 structural alignments queued behind the three hung JET runs (containers faa06dbfd91e, 21858e34fbbd,
# 1c3897f67c05), one container each, at most 2 h per alignment; afterwards the hung containers can be killed
cd /wibicomfs/STBS/alex/StructGuy_evaluation/datasets/ProteinGym_ClinVar/Output/pg_clinvar_legacy/msas
for s in call_gemme_inside_container_rescue_*.sh; do
    k=${s#call_gemme_inside_container_rescue_}; k=${k%.sh}
    nice docker run --rm --name structguy_gemme_rescue_$k --mount type=bind,source=$PWD,target=/project elodielaine/gemme:gemme bash ./$s exit > rescue_logs/rescue_$k.log 2>&1 &
done
wait
echo "RESCUE DONE $(date '+%F %T')"
