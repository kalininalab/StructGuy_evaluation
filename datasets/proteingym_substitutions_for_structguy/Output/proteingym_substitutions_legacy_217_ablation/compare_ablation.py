"""Ablation study and LASSO baseline of release legacy-oct12-v1 on the 217 ProteinGym assays.

Spearman correlation per assay for every model in this folder (predictions_by_*.tsv) and the release model, with the
evaluation of evaluations/generalization_vs_unsupervised_benchmark.py (the one of the release result 0.5018). Writes
ablation_per_dms.tsv and ablation_summary.tsv into this folder, and the table of benchmarks/baseline.ods (mean
Spearman; all features / no structural features / no evolutionary features / no interaction features;
DataSAIL / random split).
"""
import glob
import os
import sys
from statistics import mean, median

BASE = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..', '..'))
sys.path.insert(0, os.path.join(BASE, 'evaluations'))
import generalization_vs_unsupervised_benchmark as bench

HERE = os.path.dirname(os.path.abspath(__file__))
RELEASE = os.path.join(BASE, 'datasets', 'proteingym_substitutions_for_structguy', 'Output',
                       'proteingym_substitutions_legacy_217', 'predictions_by_goldstandard_strict_v5_2_df_legacy_ot.tsv')
DATASET = 'goldstandard_strict_v5_2_df_legacy'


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

runs = {'XGBoost ot (release model)': release_file(RELEASE, os.path.join(BASE, 'benchmarks', 'legacy_oct12', 'proteingym_substitutions_predicted_by_structguy_legacy.tsv.gz'))}
for path in sorted(glob.glob(os.path.join(HERE, 'predictions_by_*.tsv'))):
    name = os.path.basename(path)[len('predictions_by_'):-len('.tsv')]
    if name.endswith('_with_eval') or name.endswith('_full_eval'):
        continue
    if name.startswith('LASSO_'):
        label = 'LASSO' + (name[len(f'LASSO_{DATASET}'):] or '')
    else:
        label = 'XGBoost' + name[len(DATASET):]
    runs[label] = path

true_values = bench.parse_proteingym_true_values(
    os.path.join(BASE, 'datasets', 'ProteinGym', bench.name_of_substitutions_reference_file))
fasta = plain_fasta(os.path.join(BASE, 'datasets', 'proteingym_substitutions_for_structguy', 'proteingym_substitutions.fasta'))

rhos = {}
for label, path in runs.items():
    res = bench.calculate_structguy_performance(path, true_values, path_to_dataset_fasta=fasta)[0]
    rhos[label] = {dms_id: (ft, rho) for ft, per_dms in res.items() for dms_id, (rho, _, _) in per_dms.items()
                   if rho is not None and rho == rho}

assays = sorted(set().union(*[set(r) for r in rhos.values()]))
with open(os.path.join(HERE, 'ablation_per_dms.tsv'), 'w') as f:
    f.write('DMS_id\tFunction Type\t' + '\t'.join(runs) + '\n')
    for dms_id in assays:
        ft = next(r[dms_id][0] for r in rhos.values() if dms_id in r)
        vals = [f'{rhos[l][dms_id][1]:.4f}' if dms_id in rhos[l] else 'NA' for l in runs]
        f.write(f'{dms_id}\t{ft}\t' + '\t'.join(vals) + '\n')

summary = ['Model\tN DMS\tMean rho\tMedian rho\tMean of function-type means\n']
means = {}
for label in runs:
    vals = [v[1] for v in rhos[label].values()]
    by_ft = {}
    for ft, rho in rhos[label].values():
        by_ft.setdefault(ft, []).append(rho)
    means[label] = mean(vals)
    summary.append(f'{label}\t{len(vals)}\t{mean(vals):.4f}\t{median(vals):.4f}\t{mean(mean(v) for v in by_ft.values()):.4f}\n')
with open(os.path.join(HERE, 'ablation_summary.tsv'), 'w') as f:
    f.writelines(summary)
print(''.join(summary))


def cell(label):
    return f'{means[label]:.4f}' if label in means else 'NA'


print('Mean Spearman over the ProteinGym assays (as benchmarks/baseline.ods)')
print('Model\tsplit\tAll feats\tNo structural\tNo Evo\tNo interaction')
print(f'LASSO\tDataSAIL\t{cell("LASSO")}\t{cell("LASSO_ablated")}\t{cell("LASSO_no_evo")}\t{cell("LASSO_no_interaction")}')
print(f'LASSO\tRandom\t{cell("LASSO_random_split")}\t{cell("LASSO_ablated_random_split")}\t{cell("LASSO_no_evo_random_split")}\t{cell("LASSO_no_interaction_random_split")}')
print(f'XGBoost\tDataSAIL\t{cell("XGBoost ot (release model)")}\t{cell("XGBoost_ot_ablated")}\t{cell("XGBoost_ot_no_evo")}\t{cell("XGBoost_ot_no_interaction")}')

# Assay by assay: the release model against every other model (wins and two-sided Wilcoxon signed-rank test)
from scipy.stats import wilcoxon
release = 'XGBoost ot (release model)'
print('\nRelease model against\tassays\trelease better\tmean difference\tWilcoxon p')
for label in runs:
    if label == release:
        continue
    common = sorted(set(rhos[release]) & set(rhos[label]))
    diff = [rhos[release][d][1] - rhos[label][d][1] for d in common]
    print(f'{label}\t{len(common)}\t{sum(x > 0 for x in diff)}\t{mean(diff):.4f}\t{wilcoxon(diff).pvalue:.2g}')

# Assay by assay: every ablated model against the model with all features of the same method and split
print('\nAblated model against all features\tassays\tall features better\tmean difference\tWilcoxon p')
for label in runs:
    for kind in ('_ablated', '_no_evo', '_no_interaction'):
        if kind not in label:
            continue
        full = release if label.startswith('XGBoost') else label.replace(kind, '')
        common = sorted(set(rhos[full]) & set(rhos[label]))
        diff = [rhos[full][d][1] - rhos[label][d][1] for d in common]
        print(f'{label} vs {full}\t{len(common)}\t{sum(x > 0 for x in diff)}\t{mean(diff):.4f}\t{wilcoxon(diff).pvalue:.2g}')
