"""Leaked goldstandard_strict_v5_df model against the leakage-fixed legacy release model, per ProteinGym assay.

goldstandard_strict_v5_df contained entries similar to ProteinGym assays; goldstandard_strict_v5_2_df dropped every entry
with a best ProteinGym hit of at least 35 % sequence identity (datasets/Goldstandard/goldstandard_strict_v5_2_df_removed.tsv).
An assay counts as leaked if its best hit in goldstandard_strict_v5_df has an identity of at least 0.35
(datasets/Goldstandard/goldstandard_strict_v5_df_vs_proteingym_substitutions_proteingym_substitutions_best_hits.tsv).

Spearman per assay with the evaluation of evaluations/generalization_vs_unsupervised_benchmark.py (the one of the release
result 0.5018). The predictions of the v5_df model (October 2026) are not part of this repository. Writes leakage_v5_vs_legacy_per_dms.tsv and leakage_v5_vs_legacy_summary.tsv into this folder.
"""
import csv
import os
import sys
from statistics import mean, median

from scipy.stats import wilcoxon

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..'))
sys.path.insert(0, os.path.join(BASE, 'evaluations'))
import generalization_vs_unsupervised_benchmark as bench

PG = os.path.join(BASE, 'datasets', 'proteingym_substitutions_for_structguy')
GOLD = os.path.join(BASE, 'datasets', 'Goldstandard')
RUNS = {
    'leaked v5_df': os.path.join(PG, 'Output', 'proteingym_substitutions', 'predictions_by_goldstandard_strict_v5_df_ot.tsv'),
    'legacy v5_2_df': os.path.join(HERE, 'predictions_by_goldstandard_strict_v5_2_df_legacy_ot.tsv'),
}
HITS = os.path.join(GOLD, 'goldstandard_strict_v5_df_vs_proteingym_substitutions_proteingym_substitutions_best_hits.tsv')
THRESHOLD = 0.35


def release_file(path, packed):
    """path if it exists, else the packed copy of the release (benchmarks/legacy_oct12, *.gz)."""
    return path if os.path.exists(path) else packed


def plain_fasta(path):
    """The ProteinGym input fasta; unpacked from the .gz of the repository if needed."""
    if os.path.exists(path):
        return path
    import gzip, shutil, tempfile
    tmp = tempfile.NamedTemporaryFile(suffix='.fasta', delete=False)
    with gzip.open(f'{path}.gz', 'rb') as f_in:
        shutil.copyfileobj(f_in, tmp)
    tmp.close()
    return tmp.name


RUNS['legacy v5_2_df'] = release_file(RUNS['legacy v5_2_df'], os.path.join(BASE, 'benchmarks', 'legacy_oct12', 'proteingym_substitutions_predicted_by_structguy_legacy.tsv.gz'))

identity = {}
with open(HITS) as f:
    for row in csv.DictReader(f, delimiter='\t'):
        identity[row['entry_id']] = float(row['identity']) if row['best_hits'] not in ('', '-') else 0.

true_values = bench.parse_proteingym_true_values(os.path.join(BASE, 'datasets', 'ProteinGym', bench.name_of_substitutions_reference_file))
fasta = plain_fasta(os.path.join(PG, 'proteingym_substitutions.fasta'))
rhos = {}
for label, path in RUNS.items():
    res = bench.calculate_structguy_performance(path, true_values, path_to_dataset_fasta=fasta)[0]
    rhos[label] = {dms_id: (ft, rho) for ft, per_dms in res.items() for dms_id, (rho, _, _) in per_dms.items()
                   if rho is not None and rho == rho}

old, new = rhos['leaked v5_df'], rhos['legacy v5_2_df']
common = sorted(set(old) & set(new))
print(f'assays: leaked model {len(old)}, legacy model {len(new)}, both {len(common)}, without hit table entry '
      f'{sum(d not in identity for d in common)}')

with open(os.path.join(HERE, 'leakage_v5_vs_legacy_per_dms.tsv'), 'w') as f:
    f.write('DMS_id\tFunction Type\tbest hit identity in v5_df\tleaked\trho leaked v5_df\trho legacy v5_2_df\tdifference\n')
    for d in sorted(common, key=lambda d: (-identity.get(d, 0.), d)):
        f.write(f'{d}\t{new[d][0]}\t{identity.get(d, 0.):.3f}\t{identity.get(d, 0.) >= THRESHOLD}\t'
                f'{old[d][1]:.4f}\t{new[d][1]:.4f}\t{new[d][1] - old[d][1]:.4f}\n')

groups = {
    f'leaked (identity >= {THRESHOLD})': [d for d in common if identity.get(d, 0.) >= THRESHOLD],
    f'not leaked (identity < {THRESHOLD})': [d for d in common if identity.get(d, 0.) < THRESHOLD],
    '  identity >= 0.95': [d for d in common if identity.get(d, 0.) >= 0.95],
    f'  {THRESHOLD} <= identity < 0.95': [d for d in common if THRESHOLD <= identity.get(d, 0.) < 0.95],
    '  0 < identity < 0.35': [d for d in common if 0. < identity.get(d, 0.) < THRESHOLD],
    '  no hit': [d for d in common if identity.get(d, 0.) == 0.],
    'all': common,
}
lines = ['Group\tN\tMean rho leaked v5_df\tMean rho legacy v5_2_df\tMean difference\tMedian difference\tLegacy better\tWilcoxon p\n']
for name, ds in groups.items():
    if not ds:
        lines.append(f'{name}\t0\n')
        continue
    o = [old[d][1] for d in ds]
    n = [new[d][1] for d in ds]
    diff = [b - a for a, b in zip(o, n)]
    p = wilcoxon(n, o).pvalue if len(ds) >= 6 else float('nan')
    lines.append(f'{name}\t{len(ds)}\t{mean(o):.4f}\t{mean(n):.4f}\t{mean(diff):+.4f}\t{median(diff):+.4f}\t'
                 f'{sum(x > 0 for x in diff)}/{len(ds)}\t{p:.2g}\n')
with open(os.path.join(HERE, 'leakage_v5_vs_legacy_summary.tsv'), 'w') as f:
    f.writelines(lines)
print(''.join(lines))
