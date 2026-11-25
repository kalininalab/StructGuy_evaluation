"""Evaluates rerun predictions of release legacy-oct12-v1 and compares them with the released results.

    python evaluate_reenact.py --proteingym <predictions.tsv> [--clinvar <predictions.tsv>]

ProteinGym: Spearman correlation per assay (217 assays), mean and median, compared assay by assay with the released
values (datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217/
legacy217_vs_current_per_dms.tsv, column "StructGuy legacy 217"). Needs datasets/ProteinGym/DMS_substitutions.csv
and the ProteinGym assays (evaluations/prepare_proteingym_for_structguy.py).

ClinVar: mean protein-wise and pooled ROC AUC on the ProteinGym clinical substitutions (Benign = 1). Needs
datasets/ProteinGym_ClinVar/clinical_ProteinGym_substitutions (evaluations/prepare_clinvar_for_structguy.py).

All paths are relative to this repository. Run it in the StructGuy environment.
"""
import argparse
import gzip
import os
import shutil
import sys
import tempfile
from statistics import mean, median

BASE = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
sys.path.insert(0, os.path.join(BASE, 'evaluations'))

RELEASED_PER_DMS = os.path.join(BASE, 'datasets', 'proteingym_substitutions_for_structguy', 'Output',
                                'proteingym_substitutions_legacy_217', 'legacy217_vs_current_per_dms.tsv')
RELEASED_COLUMN = 'StructGuy legacy 217'


def dataset_fasta():
    """The ProteinGym input fasta of the release; unpacked from the .gz of the repository if needed."""
    path = os.path.join(BASE, 'datasets', 'proteingym_substitutions_for_structguy', 'proteingym_substitutions.fasta')
    if os.path.exists(path):
        return path, None
    tmp = tempfile.NamedTemporaryFile(suffix='.fasta', delete=False)
    with gzip.open(f'{path}.gz', 'rb') as f_in:
        shutil.copyfileobj(f_in, tmp)
    tmp.close()
    return tmp.name, tmp.name


def evaluate_proteingym(path):
    import generalization_vs_unsupervised_benchmark as bench

    true_values = bench.parse_proteingym_true_values(
        os.path.join(BASE, 'datasets', 'ProteinGym', bench.name_of_substitutions_reference_file))
    fasta, tmp = dataset_fasta()
    try:
        results = bench.calculate_structguy_performance(path, true_values, path_to_dataset_fasta=fasta)[0]
    finally:
        if tmp is not None:
            os.remove(tmp)
    rhos = {}
    for per_dms in results.values():
        for dms_id, (rho, _, _) in per_dms.items():
            if rho is not None and rho == rho:
                rhos[dms_id] = rho

    released = {}
    with open(RELEASED_PER_DMS) as f:
        header = f.readline().rstrip('\n').split('\t')
        col = header.index(RELEASED_COLUMN)
        for line in f:
            words = line.rstrip('\n').split('\t')
            if words[col] != 'NA':
                released[words[0]] = float(words[col])

    common = sorted(set(rhos) & set(released))
    diffs = [abs(rhos[d] - released[d]) for d in common]
    print(f'ProteinGym zero-shot: {path}')
    print(f'  assays: {len(rhos)} (released: {len(released)}, in both: {len(common)})')
    print(f'  mean Spearman: {mean(rhos.values()):.4f}, median: {median(rhos.values()):.4f}'
          f' (released: {mean(released.values()):.4f}, {median(released.values()):.4f})')
    print(f'  largest per-assay difference to the released values: {max(diffs):.4f}')


def evaluate_clinvar(path):
    import evaluate_proteingym_clinvar as ev
    from sklearn.metrics import roc_auc_score
    from structguy.util import calc_protein_wise_corr

    true_effect_dict = ev.parse_pg_clinvar(
        os.path.join(BASE, 'datasets', 'ProteinGym_ClinVar', 'clinical_ProteinGym_substitutions'))
    pred = ev.parse_predictions_table(path)
    y_true, y_pred, ids = [], [], []
    missing = 0
    for prot_id, d in true_effect_dict.items():
        for aac, label in d.items():
            if prot_id not in pred or aac not in pred[prot_id]:
                missing += 1
                continue
            y_true.append(1 if label == 'Benign' else 0)
            y_pred.append(pred[prot_id][aac])
            ids.append((prot_id, aac))
    mean_auc = calc_protein_wise_corr(y_true, y_pred, ids, roc_auc_score, mono_return_score_function=True)[1]
    print(f'ProteinGym clinical substitutions: {path}')
    print(f'  variants: {len(y_true)} (missing {missing}), proteins: {len({i[0] for i in ids})}')
    print(f'  mean protein-wise ROC AUC: {mean_auc:.4f} (released: 0.8796), pooled: {roc_auc_score(y_true, y_pred):.4f}'
          ' (released: 0.8808)')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--proteingym', help='predictions of the 217 ProteinGym assays')
    parser.add_argument('--clinvar', help='predictions of the ProteinGym clinical substitutions')
    args = parser.parse_args()
    if not args.proteingym and not args.clinvar:
        parser.error('give --proteingym and/or --clinvar')
    if args.proteingym:
        evaluate_proteingym(args.proteingym)
    if args.clinvar:
        evaluate_clinvar(args.clinvar)
