"""Mean protein-wise ROC AUC on the ProteinGym clinical track for given prediction tables.

Uses the parsers of evaluations/evaluate_proteingym_clinvar.py; Benign = 1, as there.
Usage: python evaluate_clinvar_legacy.py <predictions.tsv> [<predictions.tsv> ...]
"""
import sys
sys.path.insert(0, '/wibicomfs/STBS/alex/StructGuy_evaluation/evaluations')
import evaluate_proteingym_clinvar as ev
from structguy.util import calc_protein_wise_corr
from sklearn.metrics import roc_auc_score

true_effect_dict = ev.parse_pg_clinvar('/wibicomfs/STBS/alex/StructGuy_evaluation/datasets/ProteinGym_ClinVar/clinical_ProteinGym_substitutions')
n_true = sum(len(v) for v in true_effect_dict.values())

for path in sys.argv[1:]:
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
    pooled = roc_auc_score(y_true, y_pred)
    print(f'{path}\n  variants: {len(y_true)} of {n_true} (missing {missing}), proteins: {len({i[0] for i in ids})}\n  mean protein-wise ROC AUC: {mean_auc:.4f}  pooled ROC AUC: {pooled:.4f}')
