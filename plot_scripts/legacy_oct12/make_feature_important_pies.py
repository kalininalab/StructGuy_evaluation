"""Feature importance figures of the release model of legacy-oct12-v1 (StructGuy 1.1.0).

Plot functions from plot_scripts/make_feature_important_pies.py, grouped with the feature categories of the release
StructGuy (structguy.consts and categorize_feat_by_name of tag 1.1.0s): the structural-alignment MSA features
('... MSA structural') are structural conservation, as in the ablation study (--ablation drops them). The release code
has no sub-categories for evolutionary and amino acid features; they are assigned by name here, as the main StructGuy
does. Reads datasets/Goldstandard/Output/goldstandard_strict_v5_2_df_legacy/goldstandard_strict_v5_2_df_legacy_filtered_features.tsv
and writes feature_importance_pieplot.png and structural_feature_importance_pieplot.png into this folder.
"""
import sys
import os
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from structguy.consts import feature_categories, structural_feature_sub_categories
from structguy.util import categorize_feat_by_name

# Colorblind-safe categorical colors (adjacent ring neighbours validated for CVD separation).
# Sub-categories in the outer ring are drawn as shades of their parent's color.
CATEGORY_COLORS = {
    'Amino acid properties': '#4a3aa7',  # violet
    'Evolutionary': '#eb6834',           # orange
    'Aggregation': '#2a78d6',            # blue
    'Tertiary': '#1baf7a',               # aqua
    'Interaction': '#eda100',            # yellow
    'Predicted function type': '#e87ba4',  # magenta
}
# Ring order (clockwise from 12 o'clock); the color validation above assumes this neighbourhood
NESTED_CATEGORY_ORDER = ['Amino acid properties', 'Evolutionary', 'Structural conservation', 'Aggregation', 'Tertiary',
                         'Interaction', 'Predicted function type']
# The structural-alignment MSA features of the release (structural conservation) need their own ring
CATEGORY_COLORS['Structural conservation'] = '#7a5230'  # dark brown, much darker than its orange and blue neighbours
CATEGORY_COLORS['Structure'] = CATEGORY_COLORS['Aggregation']
TEXT_COLOR = '#222222'
LEADER_COLOR = '#888888'


def ink_for(color):
    """Dark or white text, whichever reads better on the given fill."""
    r, g, b = mpl.colors.to_rgb(color)
    luminance = 0.2126 * r + 0.7152 * g + 0.0722 * b
    return TEXT_COLOR if luminance > 0.5 else 'white'


def shade_family(base, n):
    """n shades of base, from slightly darker than base to clearly lighter."""
    rgb = np.array(mpl.colors.to_rgb(base))
    shades = []
    for t in np.linspace(-0.2, 0.55, n) if n > 1 else [0.]:
        target = np.zeros(3) if t < 0 else np.ones(3)
        shades.append(tuple(rgb + (target - rgb) * abs(t)))
    return shades


def spread_labels(ys, min_gap, y_min, y_max):
    """Shift sorted label y positions apart so neighbours are at least min_gap apart."""
    ys = list(ys)
    for i in range(1, len(ys)):
        ys[i] = max(ys[i], ys[i - 1] + min_gap)
    if ys and ys[-1] > y_max:
        ys[-1] = y_max
        for i in range(len(ys) - 2, -1, -1):
            ys[i] = min(ys[i], ys[i + 1] - min_gap)
    if ys and ys[0] < y_min:
        offset = y_min - ys[0]
        ys = [y + offset for y in ys]
    return ys


def plot_nested_importance_pie(structure_sums, outfile, min_pct_inside=4.0):
    """Inner ring: feature categories. Outer ring: their sub-categories, labelled outside with leader lines."""
    total = sum(structure_sums[cat][1] for cat in structure_sums)
    categories = [cat for cat in NESTED_CATEGORY_ORDER if cat in structure_sums]
    categories += [cat for cat in structure_sums if cat not in categories]

    inner_values, inner_labels, inner_colors = [], [], []
    outer_values, outer_labels, outer_colors = [], [], []
    for category in categories:
        sub_dict, cat_sum = structure_sums[category]
        inner_values.append(cat_sum)
        inner_labels.append(category)
        inner_colors.append(CATEGORY_COLORS[category])
        # Largest sub-category first, so it gets the darkest shade
        subs = sorted(sub_dict.items(), key=lambda kv: kv[1], reverse=True)
        for (sub_type, value), shade in zip(subs, shade_family(CATEGORY_COLORS[category], len(subs))):
            outer_values.append(value)
            outer_labels.append(sub_type)
            outer_colors.append(shade)

    fig, ax = plt.subplots(figsize=(13, 10.5), layout='constrained')
    common = dict(startangle=90, counterclock=False)

    inner_patches, _ = ax.pie(
        inner_values, colors=inner_colors, radius=0.6,
        wedgeprops={'linewidth': 2.5, 'edgecolor': 'white'}, **common)
    outer_patches, _ = ax.pie(
        outer_values, colors=outer_colors, radius=1.0,
        wedgeprops={'linewidth': 2.5, 'edgecolor': 'white', 'width': 0.4}, **common)

    # Inner ring: share on the wedge, category names in the legend (small wedges are too narrow for names)
    for patch, value in zip(inner_patches, inner_values):
        theta = np.deg2rad((patch.theta1 + patch.theta2) / 2)
        pct = 100 * value / total
        if pct < min_pct_inside:  # too thin for text; the outer label carries the percentage
            continue
        # Narrow wedges: push the text outward where the wedge is wider
        r = 0.4 if pct >= 15 else 0.47
        ax.text(r * np.cos(theta), r * np.sin(theta), f'{pct:.1f}%',
                ha='center', va='center', fontsize=17, fontweight='bold',
                color=ink_for(patch.get_facecolor()))
    ax.legend(inner_patches, inner_labels, loc='lower center', bbox_to_anchor=(0.5, -0.04),
              ncol=(len(inner_labels) + 1) // 2, fontsize=17, frameon=False, handlelength=1.2, columnspacing=1.5)

    # Outer ring: percentage inside the wedge if it fits, otherwise next to the outside label
    label_entries = {1: [], -1: []}
    for patch, label, value in zip(outer_patches, outer_labels, outer_values):
        pct = 100 * value / total
        theta = np.deg2rad((patch.theta1 + patch.theta2) / 2)
        if pct >= min_pct_inside:
            ax.text(0.8 * np.cos(theta), 0.8 * np.sin(theta), f'{pct:.1f}%',
                    ha='center', va='center', fontsize=15, fontweight='bold',
                    color=ink_for(patch.get_facecolor()))
        else:
            label = f'{label} ({pct:.1f}%)'
        side = 1 if np.cos(theta) >= 0 else -1
        label_entries[side].append((1.12 * np.sin(theta), theta, label))

    line_height = 0.085
    label_radius = 1.1
    for side, entries in label_entries.items():
        entries.sort(key=lambda e: e[0])
        # Multi-line labels need more room; use the tallest label for uniform spacing
        max_lines = max((e[2].count('\n') + 1 for e in entries), default=1)
        ys = spread_labels([e[0] for e in entries], line_height * (max_lines + 0.4), -1.35, 1.35)
        for y, (_, theta, label) in zip(ys, entries):
            x_edge, y_edge = np.cos(theta), np.sin(theta)
            x_elbow, y_elbow = 1.04 * x_edge, 1.04 * y_edge
            # Labels hug the ring instead of sitting in a fixed column, which keeps leader lines short
            # (but never inward of the wedge, or leader lines near the top/bottom would cross)
            x_text = side * max(np.sqrt(max(label_radius ** 2 - y ** 2, 0.)) + 0.06, abs(x_elbow) + 0.05)
            ax.plot([x_edge, x_elbow, x_text - side * 0.02],
                    [y_edge, y_elbow, y], color=LEADER_COLOR, linewidth=1.2, solid_capstyle='round')
            ax.text(x_text, y, label, ha='left' if side == 1 else 'right', va='center',
                    fontsize=16, fontweight='bold', color=TEXT_COLOR)

    ax.set_xlim(-2.0, 2.0)
    ax.set_ylim(-1.5, 1.45)
    ax.set_aspect('equal')
    ax.axis('off')
    ax.set_title('Feature Importance', fontsize=26, fontweight='bold', color=TEXT_COLOR, pad=12)

    plt.savefig(outfile, dpi=150)
    plt.close(fig)


# Feature categories of the release code (structguy.consts.feature_categories) -> figure category
CATEGORY_GROUP = {
    'evolutionary': 'Evolutionary',
    'amino acid properties': 'Amino acid properties',
    'function type': 'Predicted function type',
}

# Amino acid sub-categories (physico-chemical, AA ID, statistical) of the main StructGuy, for the release features
AA_SUB_CATEGORY = {
    'Blosum62': 'statistical',
    'Chemical distance': 'physico-chemical',
    'KD mean': 'physico-chemical',
    'Volume mean': 'physico-chemical',
    'Mutant AA': 'AA ID',
    'Wildtype AA': 'AA ID',
    'Relative Sequence Position': 'AA ID',
    'Sequence Position Number': 'AA ID',
    'Protein Size': 'AA ID',
}

# 'protein attributes' features without a structural sub-category in the release code, placed as the main StructGuy does
PROTEIN_ATTRIBUTE_PLACEMENT = {
    'Protein Size': ('Amino acid properties', 'AA ID'),
    'Sequence Position Number': ('Amino acid properties', 'AA ID'),
    'modres': ('Aggregation', 'geometric'),
}

SUB_TYPE_LABELS = {
    'Microenvironment': 'Conservation of\nlocal interaction',
    'Aggregation': 'Variance of features\nacross homologs',
}


def evolutionary_sub_category(name):
    source = 'gemme' if name.lower().startswith('gemme') else 'statistical'
    return f"{source} {'close' if 'close' in name else 'distant'}"


def structural_msa_sub_category(name):
    """Method of a structural-alignment MSA feature ('... MSA structural')."""
    if name.lower().startswith('gemme'):
        return 'GEMME'
    if 'PSIC' in name:
        return 'PSIC'
    if ' rate ' in name:
        return 'AA rates'
    return 'allele frequency'


def amino_acid_sub_category(name):
    if name in AA_SUB_CATEGORY:
        return AA_SUB_CATEGORY[name]
    if name.endswith(' change'):
        return 'physico-chemical'
    return 'AA ID'


def classify(name):
    """(figure category, sub-category, top-level type of the simple pie) of a feature of the release model."""
    category_id, structural_sub_id = categorize_feat_by_name(name)
    category = feature_categories[category_id]
    if name in PROTEIN_ATTRIBUTE_PLACEMENT:
        group, sub = PROTEIN_ATTRIBUTE_PLACEMENT[name]
    elif category in CATEGORY_GROUP:
        group = CATEGORY_GROUP[category]
        if group == 'Evolutionary':
            sub = evolutionary_sub_category(name)
        elif group == 'Amino acid properties':
            sub = amino_acid_sub_category(name)
        else:
            sub = category
    else:
        if structural_sub_id is None:
            raise ValueError(f'No structural sub-category for {name} ({category})')
        group = structural_feature_sub_categories[structural_sub_id]
        if name.endswith(' MSA structural'):
            sub = structural_msa_sub_category(name)
        else:
            sub = SUB_TYPE_LABELS.get(category, category)
    top = group if group in ('Evolutionary', 'Amino acid properties', 'Predicted function type') else 'Structure'
    return group, sub, top


def parse_feature_importance_file(infile):
    feature_importance_sums = {}
    structure_sums = {}
    with open(infile) as f:
        lines = f.readlines()
    for line in lines[1:]:
        words = line.rstrip('\n').split('\t')
        name, importance = words[0], float(words[1])
        group, sub, top = classify(name)
        print(f'{name}\t{top}\t{group}\t{sub!r}\t{importance:.2f}')
        feature_importance_sums[top] = feature_importance_sums.get(top, 0.) + importance
        if group not in structure_sums:
            structure_sums[group] = [{}, 0.]
        structure_sums[group][0][sub] = structure_sums[group][0].get(sub, 0.) + importance
        structure_sums[group][1] += importance
    return feature_importance_sums, structure_sums


def main():
    script_folder = os.path.dirname(os.path.abspath(__file__))
    infile = os.path.abspath(f'{script_folder}/../../datasets/Goldstandard/Output/goldstandard_strict_v5_2_df_legacy/'
                             'goldstandard_strict_v5_2_df_legacy_filtered_features.tsv')
    feature_importance_sums, structure_sums = parse_feature_importance_file(infile)
    total = sum(feature_importance_sums.values())
    for f_type, value in sorted(feature_importance_sums.items(), key=lambda kv: -kv[1]):
        print(f'{f_type}: {100 * value / total:.1f}%')
    for group, (subs, value) in structure_sums.items():
        print(f'  {group}: {100 * value / total:.1f}%', {k: round(100 * v / total, 1) for k, v in subs.items()})

    labels = ['Evolutionary', 'Amino acid properties', 'Predicted function type', 'Structure']
    x = [feature_importance_sums[f_type] for f_type in labels]
    fig, ax = plt.subplots(figsize=(6, 6), layout='constrained')
    patches, texts, pcts = ax.pie(
        x, labels=labels, autopct=lambda pct: f'{pct:.1f}%' if pct >= 3 else '',
        wedgeprops={'linewidth': 3.0, 'edgecolor': 'white'},
        textprops={'size': 'x-large'},
        startangle=90,
        counterclock=False,
        colors=[CATEGORY_COLORS[label] for label in labels],
        explode=[0.0, 0.0, 0.0, 0.1])
    plt.setp(texts, color=TEXT_COLOR, fontweight=600)
    for patch, pct in zip(patches, pcts):
        pct.set_color(ink_for(patch.get_facecolor()))
    ax.set_title('Feature Type Importance', fontsize=18)
    plt.savefig(f'{script_folder}/feature_importance_pieplot.png')
    plt.close(fig)

    plot_nested_importance_pie(structure_sums, f'{script_folder}/structural_feature_importance_pieplot.png')


if __name__ == '__main__':
    main()
