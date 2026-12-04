"""Supervised ProteinGym benchmark per function type: StructGuy (release legacy-oct12-v1, refit) and the ProteinGym
supervised models on the 217 assays.

An assay's value is the mean Spearman over the three split schemes (random, modulo, contiguous), as on the ProteinGym
leaderboard. Writes supervised_function_types.tsv into this folder: the mean per function type, the mean of the
function-type means, the mean over all assays and the mean per split scheme, sorted by the mean over all assays.
  python supervised_function_types.py [<StructGuy summary tsv> [<ProteinGym merged_scores_substitutions_DMS.csv>]]
Defaults: the release summary in this folder and benchmarks/supervised/merged_scores_substitutions_DMS.csv (see
Preparations in the README).
"""
import os
import sys
from statistics import mean

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..'))
sys.path.insert(0, os.path.join(BASE, 'plot_scripts', 'legacy_oct12'))
import supervised_benchmark_plots as sbp

summary = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'supervised_refit_benchmark_summary_20261202_165127.tsv')
merged = sys.argv[2] if len(sys.argv) > 2 else os.path.join(BASE, 'benchmarks', 'supervised', 'merged_scores_substitutions_DMS.csv')

SCHEMES = [('Random', 'fold_random_5', 'Refit random rho'),
           ('Modulo', 'fold_modulo_5', 'Refit modulo rho'),
           ('Contiguous', 'fold_contiguous_5', 'Refit contiguous rho')]


def short_name(model):
    """ProteinGym's model names without 'Augmented', e.g. 'Embeddings - Augmented - ESM1v' -> 'Embeddings - ESM1v'."""
    if model == 'OHE - Not augmented':
        return 'OHE - not augmented'
    return model.replace(' - Augmented', '')


refit = sbp.parse_refit_file(summary)
function_types = sbp.parse_function_types(os.path.join(BASE, 'datasets', 'ProteinGym', 'DMS_substitutions.csv'))
scores = sbp.parse_merged_scores_file(merged)

models = {short_name(m): {fold: scores[m][fold] for _, fold, _ in SCHEMES} for m in scores}
models['StructGuy'] = {fold: {d: v[col] for d, v in refit.items() if col in v} for _, fold, col in SCHEMES}
assays = set.intersection(*[set(per_fold[fold]) for per_fold in models.values() for _, fold, _ in SCHEMES])
fts = sorted({function_types[d] for d in assays})

table = []
for name, per_fold in models.items():
    per_assay = {d: mean(per_fold[fold][d] for _, fold, _ in SCHEMES) for d in assays}
    per_ft = {ft: mean(v for d, v in per_assay.items() if function_types[d] == ft) for ft in fts}
    per_scheme = [mean(per_fold[fold][d] for d in assays) for _, fold, _ in SCHEMES]
    table.append((name, per_ft, mean(per_ft.values()), mean(per_assay.values()), per_scheme))
table.sort(key=lambda t: -t[3])

n = {ft: sum(function_types[d] == ft for d in assays) for ft in fts}
out = os.path.join(HERE, 'supervised_function_types.tsv')
with open(out, 'w') as f:
    f.write('Model\t' + '\t'.join(f'{ft} ({n[ft]})' for ft in fts) + '\tMean of function-type means\tMean\t'
            + '\t'.join(s for s, _, _ in SCHEMES) + '\n')
    for name, per_ft, ft_mean, overall, per_scheme in table:
        f.write(f'{name}\t' + '\t'.join(f'{per_ft[ft]:.3f}' for ft in fts) + f'\t{ft_mean:.4f}\t{overall:.4f}\t'
                + '\t'.join(f'{v:.3f}' for v in per_scheme) + '\n')
print(f'{len(assays)} assays')
print(open(out).read())
