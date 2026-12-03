"""Zero-shot ProteinGym Spearman against the ClinVar ROC AUC for the models that have both (release legacy-oct12-v1).

Spearman: mean over the 217 ProteinGym substitution assays, all models evaluated alike
(datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217/legacy217_vs_current_summary.tsv).
ROC AUC: mean protein-wise AUC on ProteinGym clinical substitutions; StructGuy from
datasets/ProteinGym_ClinVar/Output/pg_clinvar_legacy/clinvar_auc_structural_msa.log, the other models from ProteinGym's
leaderboard (proteingym_Summary_performance_clinical_substitutions_AUC.csv, from
https://github.com/OATML-Markslab/ProteinGym, benchmarks/clinical_zero_shot/substitutions/AUC, commit 72c8e54).
Writes both_tasks_scatter.png into this folder.
"""
import csv
import os
import re

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.abspath(os.path.join(HERE, '..', '..'))
SPEARMAN_SUMMARY = os.path.join(BASE, 'datasets', 'proteingym_substitutions_for_structguy', 'Output',
                                'proteingym_substitutions_legacy_217', 'legacy217_vs_current_summary.tsv')
CLINVAR_LOG = os.path.join(BASE, 'datasets', 'ProteinGym_ClinVar', 'Output', 'pg_clinvar_legacy', 'clinvar_auc_structural_msa.log')
PROTEINGYM_AUC = os.path.join(HERE, 'proteingym_Summary_performance_clinical_substitutions_AUC.csv')

STRUCTGUY = 'StructGuy legacy 217'
# ProteinGym clinical leaderboard name -> name in the Spearman summary
NAME_MAP = {'PoET (200M)': 'PoET', 'TranceptEVE L': 'TranceptEVE-L', 'GEMME': 'GEMME', 'EVE': 'EVE', 'ESM-1b': 'ESM1b'}

STRUCTGUY_COLOR = '#2a78d6'
MODEL_COLOR = '#808080'
TEXT_COLOR = '#222222'
# Label offsets in points, (dx, dy); GEMME and TranceptEVE-L nearly coincide
LABEL_OFFSET = {'GEMME': (-7, -9)}


def main():
    with open(SPEARMAN_SUMMARY) as f:
        rho = {row['Model']: float(row['Mean rho']) for row in csv.DictReader(f, delimiter='\t')}
    with open(PROTEINGYM_AUC) as f:
        reader = csv.reader(f)
        header = next(reader)
        name_col, auc_col = header.index('Model_name'), header.index('Average_AUC')
        auc = {NAME_MAP[row[name_col]]: float(row[auc_col]) for row in reader if row[name_col] in NAME_MAP}
    with open(CLINVAR_LOG) as f:
        auc[STRUCTGUY] = float(re.search(r'mean protein-wise ROC AUC: ([0-9.]+)', f.read()).group(1))

    models = [m for m in auc if m in rho]
    for m in models:
        print(f'{m}\tAUC {auc[m]:.4f}\tSpearman {rho[m]:.4f}')

    fig, ax = plt.subplots(figsize=(6, 4.5), layout='constrained')
    for m in models:
        is_sg = m == STRUCTGUY
        label = 'StructGuy' if is_sg else m
        ax.scatter(auc[m], rho[m], s=70 if is_sg else 50, color=STRUCTGUY_COLOR if is_sg else MODEL_COLOR,
                   edgecolor='white', linewidth=1, zorder=3)
        dx, dy = LABEL_OFFSET.get(m, (7, 0))
        ax.annotate(label, (auc[m], rho[m]), xytext=(dx, dy), textcoords='offset points', va='center',
                    ha='left' if dx > 0 else 'right',
                    fontsize=11, fontweight='bold' if is_sg else 'normal',
                    color=STRUCTGUY_COLOR if is_sg else TEXT_COLOR)
    ax.set_xlabel('ClinVar: protein-wise mean ROC AUC')
    ax.set_ylabel("ProteinGym zero-shot: mean Spearman's rho")
    ax.grid(color='#dddddd', linewidth=0.6)
    ax.set_axisbelow(True)
    ax.margins(x=0.25, y=0.15)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    plt.savefig(os.path.join(HERE, 'both_tasks_scatter.png'), dpi=300)
    plt.close(fig)


if __name__ == '__main__':
    main()
