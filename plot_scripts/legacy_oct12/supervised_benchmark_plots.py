import sys
import os
import csv
import math
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt


FOLD_VARIABLES = ['fold_random_5', 'fold_modulo_5', 'fold_contiguous_5']

# One panel per fold variable plus one for the fold average.
# Each entry: (panel title, fold key in the merged scores, refit table columns shown in this panel)
PANELS = [
    ('Random folds', 'fold_random_5', [('Refit random rho', 'StructGuy - refitted'), ('Baseline random rho', 'StructGuy')]),
    ('Modulo folds', 'fold_modulo_5', [('Refit modulo rho', 'StructGuy - refitted'), ('Baseline modulo rho', 'StructGuy')]),
    ('Contiguous folds', 'fold_contiguous_5', [('Refit contiguous rho', 'StructGuy - refitted'), ('Baseline contiguous rho', 'StructGuy')]),
    ('Mean over folds', 'mean', [('Refit overall mean', 'StructGuy - refitted'), ('Baseline overall mean', 'StructGuy')]),
]

REFIT_COLOR = '#2a78d6'
BASELINE_COLOR = '#eb6834'
MODEL_COLOR = '#b0b0b0'


def parse_refit_file(infile):
    f = open(infile)
    lines = f.readlines()
    f.close()

    header = lines[0].rstrip('\n').split('\t')

    table = {}
    for line in lines[1:]:
        words = line.rstrip('\n').split('\t')
        if len(words) < len(header):
            continue
        dms_id = words[0]
        if dms_id == 'Average':
            continue
        table[dms_id] = {}
        for col_index, col in enumerate(header[1:], start=1):
            value_str = words[col_index]
            if value_str == '':
                continue
            value = float(value_str)
            if math.isnan(value):
                continue
            table[dms_id][col] = value

    return table


def parse_function_types(reference_file):
    # Maps DMS ids to their ProteinGym function type (coarse_selection_type, last column of DMS_substitutions.csv)
    function_types = {}
    f = open(reference_file)
    reader = csv.reader(f)
    next(reader)
    for words in reader:
        function_types[words[0]] = words[-1]
    f.close()

    # DMS ids that are named differently in the prediction tables (see evaluations/generalization_vs_unsupervised_benchmark.py)
    aliases = {
        'Q6WV12_9MAXI_Somermeyer_2022': 'Q6WV13_9MAXI_Somermeyer_2022',
        'F7YBW8_MESOW_Ding_2023': 'F7YBW7_MESOW_Ding_2023',
        'PSAE_PICP2_Tsuboyama_2023_1PSE': 'PSAE_SYNP2_Tsuboyama_2023_1PSE',
    }
    for dms_id, alias in aliases.items():
        if dms_id in function_types:
            function_types[alias] = function_types[dms_id]

    return function_types


def parse_merged_scores_file(infile):
    # Returns {model_name: {fold_variable: {dms_id: spearman}}}, including the fold average under 'mean'
    scores = {}
    f = open(infile)
    for row in csv.DictReader(f):
        value = float(row['Spearman'])
        if math.isnan(value):
            continue
        model = row['model_name']
        fold = row['fold_variable_name']
        if model not in scores:
            scores[model] = {}
        if fold not in scores[model]:
            scores[model][fold] = {}
        scores[model][fold][row['DMS_id']] = value
    f.close()

    for model in scores:
        scores[model]['mean'] = {}
        dms_ids = set.intersection(*[set(scores[model][fold].keys()) for fold in FOLD_VARIABLES])
        for dms_id in dms_ids:
            scores[model]['mean'][dms_id] = sum([scores[model][fold][dms_id] for fold in FOLD_VARIABLES]) / len(FOLD_VARIABLES)

    return scores


def median(values):
    values = sorted(values)
    n = len(values)
    if n % 2 == 1:
        return values[n // 2]
    return (values[n // 2 - 1] + values[n // 2]) / 2


def mean(values):
    return sum(values) / len(values)


def draw_diff_panel(ax, diffs, title):
    # diffs: list of (label, difference, color), drawn top to bottom in the same order as the box panels
    positions = range(1, len(diffs) + 1)
    bars = ax.barh(positions, [diff for _, diff, _ in diffs], height=0.6)
    for (_, diff, color), bar, pos in zip(diffs, bars, positions):
        bar.set_facecolor(color)
        bar.set_alpha(0.7)
        ax.text(diff, pos, f' {diff:+.3f} ', va='center', ha='left' if diff >= 0 else 'right', fontsize=7)
    ax.axvline(0, color='black', linewidth=0.8)
    ax.margins(x=0.2)
    ax.set_title(title, loc='left', fontsize=10)
    ax.grid(axis='x', color='#dddddd', linewidth=0.8)
    ax.set_axisbelow(True)
    for spine in ('top', 'right'):
        ax.spines[spine].set_visible(False)


def draw_panel(ax, boxes, title, invert=True):
    bplot = ax.boxplot([values for _, values, _ in boxes], tick_labels=[label for label, _, _ in boxes],
                       vert=False, patch_artist=True, widths=0.6,
                       medianprops={'color': 'black', 'linewidth': 1.5},
                       flierprops={'marker': 'o', 'markersize': 2, 'alpha': 0.5})

    for (_, _, color), patch in zip(boxes, bplot['boxes']):
        patch.set_facecolor(color)
        patch.set_alpha(0.7)

    # With sharey only one axis per row may invert, otherwise the shared axis flips back
    if invert:
        ax.invert_yaxis()
    ax.set_title(title, loc='left', fontsize=10)
    ax.tick_params(axis='y', labelsize=8)
    ax.grid(axis='x', color='#dddddd', linewidth=0.8)
    ax.set_axisbelow(True)
    for spine in ('top', 'right'):
        ax.spines[spine].set_visible(False)


def main():
    script_path = os.path.abspath(sys.argv[0])
    script_folder = os.path.abspath(script_path.rsplit('/', 1)[0])

    evaluations_folder = os.path.abspath(f'{script_folder}/../../evaluations/')
    benchmarks_folder = os.path.abspath(f'{script_folder}/../../benchmarks/')

    if len(sys.argv) > 1:
        refit_file = sys.argv[1]
    else:
        refit_file = f'{benchmarks_folder}/supervised/refit_cv_splits/goldstandard_strict_v5_2_df_legacy_ot/supervised_refit_benchmark_summary_20261202_165127.tsv'

    if len(sys.argv) > 2:
        merged_scores_file = sys.argv[2]
    else:
        merged_scores_file = f'{benchmarks_folder}/supervised/merged_scores_substitutions_DMS.csv'

    reference_file = os.path.abspath(f'{script_folder}/../../datasets/ProteinGym/DMS_substitutions.csv')

    refit_table = parse_refit_file(refit_file)
    function_types = parse_function_types(reference_file)
    scores = parse_merged_scores_file(merged_scores_file)

    # Restrict all boxes to the DMS present in both tables
    common_dms = set(refit_table.keys())
    for model in scores:
        for fold in scores[model]:
            common_dms &= set(scores[model][fold].keys())
    common_dms = sorted(common_dms)

    # One column of panels per DMS subset
    dms_subsets = [
        ('All DMS', common_dms),
        ('Stability DMS', [dms_id for dms_id in common_dms if function_types[dms_id] == 'Stability']),
        ('Other function types DMS', [dms_id for dms_id in common_dms if function_types[dms_id] != 'Stability']),
    ]

    # panel_boxes[row][column] = list of (label, values, color)
    panel_boxes = []
    for title, fold, refit_columns in PANELS:
        row = []
        for _, dms_ids in dms_subsets:
            boxes = []
            for model in scores:
                boxes.append((model, [scores[model][fold][dms_id] for dms_id in dms_ids], MODEL_COLOR))
            for col, label in refit_columns:
                color = BASELINE_COLOR if label == 'StructGuy' else REFIT_COLOR
                boxes.append((label, [refit_table[dms_id][col] for dms_id in dms_ids if col in refit_table[dms_id]], color))
            row.append(boxes)

        # Order boxes by median in the first column and keep that order in all columns, so rows stay aligned
        order = sorted(range(len(row[0])), key=lambda i: median(row[0][i][1]), reverse=True)
        panel_boxes.append((title, [[boxes[i] for i in order] for boxes in row]))

    height_ratios = [len(row[0]) for _, row in panel_boxes]
    # Extra last column: mean over Stability DMS minus mean over other function type DMS, one bar per model
    fig, axes = plt.subplots(len(PANELS), len(dms_subsets) + 1, sharey='row', layout='constrained',
                             figsize=(5.3 * (len(dms_subsets) + 1), 0.28 * sum(height_ratios) + 2),
                             gridspec_kw={'height_ratios': height_ratios})

    # Box panels share one x-axis, difference panels share another
    for row_axes in axes:
        for col_index, ax in enumerate(row_axes):
            if col_index < len(dms_subsets):
                if ax is not axes[0][0]:
                    ax.sharex(axes[0][0])
            elif ax is not axes[0][-1]:
                ax.sharex(axes[0][-1])

    for row_index, (title, row) in enumerate(panel_boxes):
        for col_index, boxes in enumerate(row):
            draw_panel(axes[row_index][col_index], boxes, f'{title} - {dms_subsets[col_index][0]}',
                       invert=(col_index == 0))

        subset_names = [name for name, _ in dms_subsets]
        stability_boxes = row[subset_names.index('Stability DMS')]
        other_boxes = row[subset_names.index('Other function types DMS')]
        diffs = []
        for (label, stability_values, color), (_, other_values, _) in zip(stability_boxes, other_boxes):
            diffs.append((label, mean(stability_values) - mean(other_values), color))
        draw_diff_panel(axes[row_index][-1], diffs, f'{title} - Stability - Other')

    for ax in axes.flat:
        ax.label_outer()

    for col_index, (subset_name, dms_ids) in enumerate(dms_subsets):
        axes[-1][col_index].set_xlabel(f"Spearman's rho (n = {len(dms_ids)} DMS)")
    axes[-1][-1].set_xlabel("Difference in mean Spearman's rho")

    outfile = f'{script_folder}/supervised_refit_benchmark_boxplots.png'

    plt.savefig(outfile, dpi=300)
    plt.clf()
    plt.cla()
    plt.close()

    # Separate figure with only the 'Mean over folds - All DMS' panel
    title, row = panel_boxes[-1]
    boxes = row[0]
    fig, ax = plt.subplots(layout='constrained', figsize=(8, 0.28 * len(boxes) + 1))
    draw_panel(ax, boxes, f'{title} - {dms_subsets[0][0]}')
    ax.set_xlabel(f"Spearman's rho (n = {len(dms_subsets[0][1])} DMS)")

    outfile = f'{script_folder}/supervised_refit_benchmark_boxplot_mean_all_dms.png'

    plt.savefig(outfile, dpi=300)
    plt.clf()
    plt.cla()
    plt.close()


if __name__ == '__main__':
    main()
