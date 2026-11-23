"""Splits the multi-SAV table of the merged StructMAn proteins into the ProteinGym assays, like build_217_assay_table.py.

Rows of merged proteins are replaced by the multi-SAVs each assay of the group measured, under its own DMS id and with its
own effect value. Rows of proteins that were never merged are written unchanged.
"""
import csv
import sys

BASE = '/wibicomfs/STBS/alex/StructGuy_evaluation/datasets'
SRC = f'{BASE}/proteingym_substitutions_for_structguy/Output/proteingym_substitutions/proteingym_substitutions_deep.multi_savs.tsv'
OUT = f'{BASE}/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217/proteingym_substitutions_legacy_217.multi_savs.tsv'
DATASET_FASTA = f'{BASE}/proteingym_substitutions_for_structguy/proteingym_substitutions.fasta'
REFERENCE = f'{BASE}/ProteinGym/DMS_substitutions.csv'

csv.field_size_limit(sys.maxsize)

groups = {}
for row in csv.DictReader(open(REFERENCE)):
    groups.setdefault(row['target_seq'], []).append(row['DMS_id'])
rep_ids = set(l[1:].split()[0] for l in open(f'{BASE}/proteingym_substitutions_for_structguy/Output/proteingym_substitutions/proteingym_substitutions_deep.protein_sequences.fasta') if l[0] == '>')
members_of_rep = {}
for members in groups.values():
    if len(members) > 1:
        reps = [m for m in members if m in rep_ids]
        assert len(reps) == 1, (members, reps)
        members_of_rep[reps[0]] = members
grouped = {m for ms in members_of_rep.values() for m in ms}

multis = {dms_id: [] for dms_id in grouped}
current = None
with open(DATASET_FASTA) as f:
    for line in f:
        if line[0] == '>':
            current = multis.get(line[1:].split()[0])
        elif current is not None and line[0] == '<':
            aac, tag = line[1:].rstrip('\n').split(' ', 1)
            if ',' in aac:
                current.append((aac.replace(',', ':'), tag))

n_old = {}
with open(SRC) as f, open(OUT, 'w') as out:
    out.write(f.readline())
    for line in f:
        prot_id = line.split('\t', 1)[0]
        if prot_id in members_of_rep:
            n_old[prot_id] = n_old.get(prot_id, 0) + 1
            continue
        out.write(line)
    for rep, members in members_of_rep.items():
        for dms_id in members:
            for savs, tag in multis[dms_id]:
                out.write(f'{dms_id}\t{savs}\t{tag}\n')
            if multis[dms_id] or rep in n_old:
                print(f'{dms_id}\tmulti-SAVs={len(multis[dms_id])}\t(merged rows of {rep}: {n_old.get(rep, 0)})')
