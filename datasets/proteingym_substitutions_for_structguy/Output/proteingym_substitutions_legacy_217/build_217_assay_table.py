"""Expands the legacy ProteinGym processed feature table from 187 StructMAn proteins to the 217 ProteinGym assays.

StructMAn merges assays with identical sequences into one protein (24 groups, 30 assays without own rows). Their merged
rows carry the mean target value of all assays in the group and the function type of one of them. Here every assay of
such a group gets its own copy of the group's rows, with its own DMS id, its own target values (None for variants it did
not measure) and its own function type. Rows of assays that were never merged are written unchanged.
"""
import csv
import sys

BASE = '/wibicomfs/STBS/alex/StructGuy_evaluation/datasets'
SRC = f'{BASE}/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy/proteingym_substitutions_legacy_structguy_features_processed.tsv'
OUT = f'{BASE}/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217/proteingym_substitutions_legacy_217_structguy_features_processed.tsv'
DATASET_FASTA = f'{BASE}/proteingym_substitutions_for_structguy/proteingym_substitutions.fasta'
REFERENCE = f'{BASE}/ProteinGym/DMS_substitutions.csv'

csv.field_size_limit(sys.maxsize)

# Assay groups with identical target sequences, and the function type of every assay
groups = {}
function_types = {}
for row in csv.DictReader(open(REFERENCE)):
    groups.setdefault(row['target_seq'], []).append(row['DMS_id'])
    function_types[row['DMS_id']] = row['coarse_selection_type']

# The representative of a group is the member that has rows in the processed table
present = set()
with open(SRC) as f:
    header = f.readline()
    for line in f:
        present.add(line.split('\t', 1)[0])

members_of_rep = {}
for members in groups.values():
    if len(members) < 2:
        continue
    reps = [m for m in members if m in present]
    assert len(reps) == 1, (members, reps)
    members_of_rep[reps[0]] = members
grouped = {m for ms in members_of_rep.values() for m in ms}
print(f'{len(present)} proteins in the table, {len(members_of_rep)} merged groups with {len(grouped)} assays')

# Single substitution effects of every grouped assay, from the StructGuy input file
effects = {dms_id: {} for dms_id in grouped}
current = None
with open(DATASET_FASTA) as f:
    for line in f:
        if line[0] == '>':
            dms_id = line[1:].split()[0]
            current = effects.get(dms_id)
        elif current is not None and line[0] == '<':
            aac, tag = line[1:].rstrip('\n').split(' ', 1)
            if ',' in aac:
                continue
            current[aac] = tag.split('#effect:', 1)[1]

columns = header.rstrip('\n').split('\t')
target_col = columns.index('Target value')
tags_col = columns.index('Tags')
ft_col = columns.index('Function Type')

n_rows = {}
with open(SRC) as f, open(OUT, 'w') as out:
    out.write(f.readline())
    for line in f:
        prot_id = line.split('\t', 1)[0]
        if prot_id not in members_of_rep:
            out.write(line)
            n_rows[prot_id] = n_rows.get(prot_id, 0) + 1
            continue
        fields = line.rstrip('\n').split('\t')
        aac = fields[1]
        for dms_id in members_of_rep[prot_id]:
            fields[0] = dms_id
            value = effects[dms_id].get(aac)
            fields[target_col] = value if value is not None else 'None'
            fields[tags_col] = f'#effect:{value}' if value is not None else '-'
            fields[ft_col] = function_types[dms_id]
            out.write('\t'.join(fields) + '\n')
            n_rows[dms_id] = n_rows.get(dms_id, 0) + 1

# Every measured single substitution of a grouped assay should have a row
for dms_id in sorted(grouped):
    print(f'{dms_id}\t{function_types[dms_id]}\trows={n_rows.get(dms_id, 0)}\tmeasured singles={len(effects[dms_id])}')
print(f'{len(n_rows)} assays written')
