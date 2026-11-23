import sys
sys.path.insert(0, '/wibicomfs/STBS/alex/StructGuy_evaluation/evaluations')
import evaluate_proteingym_clinvar as ev
from sklearn.metrics import roc_auc_score
from statistics import mean
D = '/wibicomfs/STBS/alex/StructGuy_evaluation/datasets/ProteinGym_ClinVar'
fixed = set()
for l in open(f'{D}/Output/pg_clinvar/pg_clinvar_deep.protein_sequences.fasta'):
    pass
old = [l[1:].strip() for l in open(f'{D}/Output/pg_clinvar/pg_clinvar.protein_sequences.fasta') if l.startswith('>')]
new = set(l[1:].strip() for l in open(f'{D}/Output/pg_clinvar/pg_clinvar_deep.protein_sequences.fasta') if l.startswith('>'))
fixed = set(old) - new
true = ev.parse_pg_clinvar(f'{D}/clinical_ProteinGym_substitutions')
models = {'legacy': f'{D}/Output/pg_clinvar_legacy/predictions_by_goldstandard_strict_v5_2_df_legacy_ot.tsv',
          'v5_df_oct2': f'{D}/Output/pg_clinvar/predictions_by_goldstandard_strict_v5_df_ot.tsv'}
per = {}
for name, p in models.items():
    pred = ev.parse_predictions_table(p)
    per[name] = {}
    for prot, d in true.items():
        y = [1 if v == 'Benign' else 0 for v in d.values()]
        if len(set(y)) < 2: continue
        x = [pred[prot][a] for a in d]
        per[name][prot] = roc_auc_score(y, x)
for name in per:
    a = [v for k, v in per[name].items() if k in fixed]; b = [v for k, v in per[name].items() if k not in fixed]
    print(f'{name}: fixed-ID proteins n={len(a)} mean AUC={mean(a):.4f} | others n={len(b)} mean AUC={mean(b):.4f}')
common = set(per['legacy']) & set(per['v5_df_oct2'])
diff = sorted(((per['legacy'][k] - per['v5_df_oct2'][k], k) for k in common))
print('legacy better on', sum(d > 0 for d, _ in diff), 'of', len(diff))
print('worst:', [(k, round(d, 3)) for d, k in diff[:5]])
# constant predictions per protein?
pred = ev.parse_predictions_table(models['legacy'])
const = [k for k in true if len(set(pred[k][a] for a in true[k])) == 1 and len(true[k]) > 2]
print('legacy proteins with constant predictions over their ClinVar variants:', len(const))
