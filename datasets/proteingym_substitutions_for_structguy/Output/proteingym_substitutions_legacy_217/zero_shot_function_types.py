"""Zero-shot ProteinGym benchmark per function type: StructGuy (release legacy-oct12-v1) and the ProteinGym zero-shot
models on the 217 assays.

Reads legacy217_vs_current_per_dms.tsv (compare_legacy217_vs_current.py) in this folder, leaves out the other
StructGuy models of that table and writes zero_shot_function_types.tsv: the mean Spearman per function type, the mean
of the function-type means and the mean over all assays, sorted by the latter.
"""
import csv
import os
from statistics import mean

HERE = os.path.dirname(os.path.abspath(__file__))
RELEASE = 'StructGuy legacy 217'
OTHER_STRUCTGUY = ('StructGuy legacy merged', 'StructGuy current (hp_nov_04_2026)', 'StructGuy current (hp_for_ptt_xgb)')

with open(os.path.join(HERE, 'legacy217_vs_current_per_dms.tsv')) as f:
    rows = list(csv.DictReader(f, delimiter='\t'))
models = [c for c in rows[0] if c not in ('DMS_id', 'Function Type') and c not in OTHER_STRUCTGUY]
fts = sorted({r['Function Type'] for r in rows})


def value(r, m):
    return float(r[m]) if r[m] not in ('', 'NA') else None


table = []
for m in models:
    per_ft = {ft: mean(v for r in rows if r['Function Type'] == ft and (v := value(r, m)) is not None) for ft in fts}
    overall = mean(v for r in rows if (v := value(r, m)) is not None)
    table.append(('StructGuy' if m == RELEASE else m, per_ft, mean(per_ft.values()), overall))
table.sort(key=lambda t: -t[3])

with open(os.path.join(HERE, 'zero_shot_function_types.tsv'), 'w') as f:
    n = {ft: sum(r['Function Type'] == ft for r in rows) for ft in fts}
    f.write('Model\t' + '\t'.join(f'{ft} ({n[ft]})' for ft in fts) + '\tMean of function-type means\tMean\n')
    for name, per_ft, ft_mean, overall in table:
        f.write(f'{name}\t' + '\t'.join(f'{per_ft[ft]:.3f}' for ft in fts) + f'\t{ft_mean:.4f}\t{overall:.4f}\n')
print(open(os.path.join(HERE, 'zero_shot_function_types.tsv')).read())
