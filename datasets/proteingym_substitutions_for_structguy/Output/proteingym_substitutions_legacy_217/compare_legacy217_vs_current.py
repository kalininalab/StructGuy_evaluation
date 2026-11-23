"""Per-DMS Spearman of the legacy StructGuy model on the 217-assay table (one entry per assay) vs the merged-table legacy run, the current models and the zero-shot models.

Original: Per-DMS Spearman of the legacy StructGuy model vs the current models and the ProteinGym zero-shot models.

Uses the evaluation functions of evaluations/generalization_vs_unsupervised_benchmark.py without running its
main(), which would overwrite the shared result files in evaluations/. Writes into this folder only.
"""
import os
import sys
from statistics import mean, median

EVAL = '/wibicomfs/STBS/alex/StructGuy_evaluation/evaluations'
sys.path.insert(0, EVAL)
import generalization_vs_unsupervised_benchmark as bench

BASE = '/wibicomfs/STBS/alex/StructGuy_evaluation'
OUT = f'{BASE}/datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217'
OLD = f'{BASE}/datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy'
CUR = f'{BASE}/datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions'

structguy_runs = {
    'StructGuy legacy 217': f'{OUT}/predictions_by_goldstandard_strict_v5_2_df_legacy_ot.tsv',
    'StructGuy legacy merged': f'{OLD}/predictions_by_goldstandard_strict_v5_2_df_legacy_ot.tsv',
    'StructGuy current (hp_nov_04_2026)': f'{CUR}/predictions_by_goldstandard_strict_v5_2_df_deep_ot_hp-hp_nov_04_2026_trained-2026-11-12_1233.tsv',
    'StructGuy current (hp_for_ptt_xgb)': f'{CUR}/predictions_by_goldstandard_strict_v5_2_df_deep_ot_hp-hp_for_ptt_xgb_trained-2026-11-12_1010.tsv',
}

true_values_dict = bench.parse_proteingym_true_values(f'{BASE}/datasets/ProteinGym/{bench.name_of_substitutions_reference_file}')
dataset_fasta = f'{BASE}/datasets/proteingym_substitutions_for_structguy/proteingym_substitutions.fasta'

results = {}
for name, path in structguy_runs.items():
    results[name] = bench.calculate_structguy_performance(path, true_values_dict, path_to_dataset_fasta=dataset_fasta)[0]

zeroshot_folder = f'{BASE}/benchmarks/zeroshot/'
for model_name, (_, _, effect_label) in bench.proteingym_subs_benchmark_dict.items():
    results[model_name] = bench.calculate_proteingym_performance(zeroshot_folder, 'mutant', effect_label, true_values_dict)[0]


def flatten(res):
    """{dms_id: (function_type, rho_total, rho_sav)}"""
    flat = {}
    for function_type, per_dms in res.items():
        for dms_id, (rho, sav_rho, _) in per_dms.items():
            flat[dms_id] = (function_type, rho, sav_rho)
    return flat


flat = {name: flatten(res) for name, res in results.items()}
legacy = 'StructGuy legacy 217'

# Common DMS set: assays every StructGuy run has a finite value for
def finite(x):
    return x is not None and x == x

common = set(flat[legacy])
for name in structguy_runs:
    common &= {d for d, v in flat[name].items() if finite(v[1])}
common = sorted(common)

rows = ['DMS_id\tFunction Type\t' + '\t'.join(flat.keys()) + '\n']
for dms_id in sorted(set().union(*[set(f) for f in flat.values()])):
    ft = next((flat[n][dms_id][0] for n in flat if dms_id in flat[n]), '')
    vals = [f'{flat[n][dms_id][1]:.4f}' if dms_id in flat[n] and finite(flat[n][dms_id][1]) else 'NA' for n in flat]
    rows.append(f'{dms_id}\t{ft}\t' + '\t'.join(vals) + '\n')
with open(f'{OUT}/legacy217_vs_current_per_dms.tsv', 'w') as f:
    f.writelines(rows)

summary = ['Model\tN DMS\tMean rho\tMedian rho\tMean of function-type means\tWins vs legacy\n']
for name in flat:
    vals = {d: flat[name][d] for d in common if d in flat[name] and finite(flat[name][d][1])}
    rhos = [v[1] for v in vals.values()]
    by_ft = {}
    for ft, rho, _ in vals.values():
        by_ft.setdefault(ft, []).append(rho)
    ft_mean = mean(mean(v) for v in by_ft.values())
    wins = sum(1 for d in vals if vals[d][1] > flat[legacy][d][1]) if name != legacy else '-'
    summary.append(f'{name}\t{len(vals)}\t{mean(rhos):.4f}\t{median(rhos):.4f}\t{ft_mean:.4f}\t{wins}\n')
    if name == legacy:
        ft_lines = {ft: (len(v), mean(v)) for ft, v in by_ft.items()}

with open(f'{OUT}/legacy217_vs_current_summary.tsv', 'w') as f:
    f.writelines(summary)

print(f'Common DMS assays: {len(common)}')
print(''.join(summary))

# Per function type for the StructGuy runs
print('Per function type (mean rho over common DMS):')
fts = sorted({flat[legacy][d][0] for d in common})
print('Function Type\tN\t' + '\t'.join(structguy_runs))
for ft in fts:
    ds = [d for d in common if flat[legacy][d][0] == ft]
    print(f'{ft}\t{len(ds)}\t' + '\t'.join(f'{mean(flat[n][d][1] for d in ds):.4f}' for n in structguy_runs))

# DMS assays missing in the legacy predictions
for name in structguy_runs:
    missing = sorted(set(flat[name]) - set(flat[legacy]))
    if name != legacy and missing:
        print(f'In {name} but not in legacy: {len(missing)}: {missing[:10]}')
