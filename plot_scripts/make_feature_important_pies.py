import sys
import os
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

from structguy.consts import feature_categories, structural_feature_sub_categories
from structguy.util import categorize_feat_by_name

subtype_map = [
    'Evolutionary',
    'Structure',
    'Structure',
    'Structure',
    'Amino acid properties',
    'Structure',
    'Structure',
    'Structure',
    'Structure',
    'Structure',
    'Amino acid properties',
    'Amino acid properties',
    'Structure'
]


def parse_feature_importance_file(infile):
    f = open(infile, 'r')
    lines = f.readlines()
    f.close()

    feature_importance_sums = {}
    structure_sums = {}

    sub_type_dict = {
        'Microenvironment' : 'Conservation of\nlocal interaction',
        'Aggregation' : 'Variance of features\nacross homologs'
    }

    print(f'{structural_feature_sub_categories=}')

    for line in lines[1:]:
        words = line[:-1].split('\t')
        importance = float(words[1])
        sub_type_id, structural_sub_type_id = categorize_feat_by_name(words[0])
        
        sub_type = feature_categories[sub_type_id]
        f_type = subtype_map[sub_type_id]
        if structural_sub_type_id is None:
            structural_subtype = None
        elif len(structural_feature_sub_categories) > structural_sub_type_id:
            structural_subtype = structural_feature_sub_categories[structural_sub_type_id]
        else:
            structural_subtype = None
        
        print(f'{words[0]} {f_type=} {sub_type=} {structural_sub_type_id=} {structural_subtype=}')
        if f_type not in feature_importance_sums:
            feature_importance_sums[f_type] = 0.
        feature_importance_sums[f_type] += importance
        
        if sub_type in sub_type_dict:
            sub_type = sub_type_dict[sub_type]

        if f_type == 'Structure':
            
            if structural_subtype not in structure_sums:
                structure_sums[structural_subtype] = [{}, 0.]
            if sub_type not in structure_sums[structural_subtype][0]:
                structure_sums[structural_subtype][0][sub_type] = 0.
            structure_sums[structural_subtype][0][sub_type] += importance
            structure_sums[structural_subtype][1] += importance

    return feature_importance_sums, structure_sums

def plot_structural_sub_type_pie(data_dict, structural_sub_type, script_folder):
    x = []
    labels = []
    for sub_type in data_dict:
        x.append(data_dict[sub_type])
        labels.append(sub_type)
        

    fig, ax = plt.subplots(figsize=(6, 6), layout='constrained')

    colors = ['darkolivegreen', 'green', 'forestgreen', 'darkgreen']
    patches, texts, pcts = ax.pie(
        x, labels=labels, autopct='%.1f%%', colors= colors,
        wedgeprops={'linewidth': 3.0, 'edgecolor': 'white'},
        textprops={'size': 'x-large'},
        startangle=90)
    # For each wedge, set the corresponding text label color to the wedge's
    # face color.
    for i, patch in enumerate(patches):
        texts[i].set_color(patch.get_facecolor())
    plt.setp(pcts, color='white')
    plt.setp(texts, fontweight=600)
    ax.set_title('Feature Type Importance', fontsize=18)

    #plt.tight_layout()
    #"""

    outfile = f'{script_folder}/{structural_sub_type}_importance_pieplot.png'
    plt.savefig(outfile)

    plt.clf()
    plt.cla()
    plt.close()

def main():
    script_path = os.path.abspath(sys.argv[0])
    script_folder = os.path.abspath(script_path.rsplit('/', 1)[0])

    mgs_dataset_folder = os.path.abspath(f'{script_folder}/../datasets/Goldstandard/Output/goldstandard_strict/goldstandard_strict_filtered_features.tsv')

    feature_importance_sums, structure_sums = parse_feature_importance_file(mgs_dataset_folder)

    print(feature_importance_sums, structure_sums)

    x = []
    labels = ['Evolutionary', 'Amino acid properties', 'Structure']
    for f_type in labels:
        x.append(feature_importance_sums[f_type])

    print(labels)

    explode = [0.0, 0.0, 0.1]

    fig, ax = plt.subplots(figsize=(6, 6), layout='constrained')

    patches, texts, pcts = ax.pie(
        x, labels=labels, autopct='%.1f%%',
        wedgeprops={'linewidth': 3.0, 'edgecolor': 'white'},
        textprops={'size': 'x-large'},
        startangle=90,
        explode= explode)
    # For each wedge, set the corresponding text label color to the wedge's
    # face color.
    for i, patch in enumerate(patches):
        texts[i].set_color(patch.get_facecolor())
    plt.setp(pcts, color='white')
    plt.setp(texts, fontweight=600)
    ax.set_title('Feature Type Importance', fontsize=18)

    #plt.tight_layout()
    #"""

    outfile = f'{script_folder}/feature_importance_pieplot.png'
    plt.savefig(outfile)

    plt.clf()
    plt.cla()
    #plt.close()

    #"""
    greens = ['green', 'forestgreen', 'springgreen']
    oranges = ['orange', 'wheat', 'darkorange']
    blues = ['blue','dodgerblue', 'royalblue', 'navy']
    cyans = ['cyan', 'darkcyan', 'turquoise']

    color_tree = [greens, oranges, blues, cyans]

    x = [feature_importance_sums['Evolutionary'], feature_importance_sums['Amino acid properties']]
    labels = ['Evolutionary', 'Amino acid properties']
    colors = ['darkkhaki', 'purple']
    outer_data = [feature_importance_sums['Evolutionary'], feature_importance_sums['Amino acid properties']]
    outer_labels = ['evolutionary', 'amino acid properties']
    outer_colors = ['darkkhaki', 'purple']

    for index, structural_sub_type in enumerate(structure_sums):
        x.append(structure_sums[structural_sub_type][1])
        labels.append(structural_sub_type)
        colors.append(color_tree[index][0])
        #plot_structural_sub_type_pie(structure_sums[structural_sub_type][0], structural_sub_type, script_folder)
        for sub_index, subtype in enumerate(structure_sums[structural_sub_type][0]):
            outer_data.append(structure_sums[structural_sub_type][0][subtype])
            outer_labels.append(subtype)
            outer_colors.append(color_tree[index][sub_index])

    fig, ax = plt.subplots(figsize=(15, 15), layout='constrained')

    #colors = ['darkkhaki', 'purple', 'green', 'orange', 'blue',  'cyan']
    patches, texts, pcts = ax.pie(
        x, autopct='%.1f%%', colors= colors,
        radius=0.6,
        wedgeprops={'linewidth': 3.0, 'edgecolor': 'white', 'width': 0.6},
        textprops={'size': 'x-large'},
        startangle=90,
        )
    
    ax.legend(patches, labels,
        fontsize = 20,
        loc="lower left",
        bbox_to_anchor=(0.9, 0, 0.5, 1))

    #colors = ['darkkhaki', 'purple', 'green', 'forestgreen', 'orange', 'blue','dodgerblue', 'royalblue', 'navy',  'cyan', 'darkcyan']
    patches, texts, pcts = ax.pie(
        outer_data, labels=outer_labels, autopct='%.1f%%', colors= outer_colors,
        radius=1.0,
        pctdistance=.8,
        wedgeprops={'linewidth': 3.0, 'edgecolor': 'white', 'width' : 0.4},
        textprops={'size': 'x-large'},
        startangle=90)
    # For each wedge, set the corresponding text label color to the wedge's
    # face color.
    for i, patch in enumerate(patches):
        texts[i].set_color(patch.get_facecolor())

    plt.setp(pcts, color='white')
    plt.setp(texts, fontweight=600)
    ax.set_title('Feature Importance', fontsize=24, fontweight="bold")

    #plt.tight_layout()
    #"""

    outfile = f'{script_folder}/structural_feature_importance_pieplot.png'
    plt.savefig(outfile)

    plt.clf()
    plt.cla()
    plt.close()


if __name__ == '__main__':
    main()