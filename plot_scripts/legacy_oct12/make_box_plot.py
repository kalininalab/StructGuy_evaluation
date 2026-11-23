import sys
import os
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

from structguy.util import median

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from supervised_benchmark_plots import parse_function_types

def parse_data_file(infile):
    f = open(infile)
    lines = f.readlines()
    f.close()

    model_dict = {
        'StructGuy ptt' : 'StructGuy',
        'StructGuy ot' : None
    }

    model_ids = lines[0][:-1].split('\t')[1:]
    dms_ids = []
    data = []
    for index, model_id in enumerate(model_ids):
        data.append([])
        if model_id in model_dict:
            model_ids[index] = model_dict[model_id]

    for line in lines[1:]:
        words = line[:-1].split('\t')
        dms_ids.append(words[0])
        corr_strs = words[1:]
        for model_index, corr_str in enumerate(corr_strs):
            data[model_index].append(float(corr_str))

    return model_ids, dms_ids, data


def style_x_axis(ax):
    # Tick every 0.1 with a fine vertical grid line at each tick
    ax.xaxis.set_major_locator(MultipleLocator(0.1))
    ax.grid(axis='x', color='#dddddd', linewidth=0.6)
    ax.set_axisbelow(True)


def draw_diff_bars(ax, diffs, title):
    # One bar per model, at the same positions as the boxes of the box panels
    positions = range(1, len(diffs) + 1)
    ax.barh(positions, diffs, height=0.6, color='#2a78d6')
    for pos, diff in zip(positions, diffs):
        ax.text(diff, pos, f' {diff:+.3f} ', va='center', ha='left' if diff >= 0 else 'right', fontsize=8)
    ax.axvline(0, color='black', linewidth=0.8)
    ax.xaxis.set_major_locator(MultipleLocator(0.05))
    ax.grid(axis='x', color='#dddddd', linewidth=0.6)
    ax.set_axisbelow(True)
    ax.margins(x=0.25)
    ax.set_title(title, loc='left')
    ax.set_xlabel("Difference in mean Spearman's rho")


def mean_differences(data_a, data_b):
    return [sum(a) / len(a) - sum(b) / len(b) for a, b in zip(data_a, data_b)]


def filter_dms(data, dms_ids, keep):
    indices = [i for i, dms_id in enumerate(dms_ids) if keep(dms_id)]
    return [[spears[i] for i in indices] for spears in data], len(indices)


def sort_by_median(model_ids, data):
    tuple_list = []
    for model_index, model_id in enumerate(model_ids):
        if model_id is None:
            continue
        spears = data[model_index]
        med_spear = median(spears)
        tuple_list.append((med_spear, model_id, data[model_index]))

    tuple_list = sorted(tuple_list, key=lambda x:x[0])

    new_model_ids = []
    new_data = []
    for _, model_id, spears in tuple_list:
        new_model_ids.append(model_id)
        new_data.append(spears)

    return new_model_ids, new_data



def main():
    script_path = os.path.abspath(sys.argv[0])
    script_folder = os.path.abspath(script_path.rsplit('/', 1)[0])

    evaluations_folder = os.path.abspath(f'{script_folder}/../../evaluations/')

    data_file = f'{script_folder}/model_dms_corr_matrix.tsv'

    model_ids, dms_ids, data = parse_data_file(data_file)
    function_types = parse_function_types(os.path.abspath(f'{script_folder}/../../datasets/ProteinGym/DMS_substitutions.csv'))

    model_ids, data = sort_by_median(model_ids, data)

    fig, ax = plt.subplots(layout='constrained')
    ax.set_xlabel("Spearman's rho")

    bplot = ax.boxplot(data,
                    tick_labels=model_ids, vert=False)  # will be used to label x-ticks
    style_x_axis(ax)

    #ax.tick_params('x', rotation='vertical')

    outfile = f'{script_folder}/spearmans_rho_boxplots.png'

    plt.savefig(outfile)
    plt.clf()
    plt.cla()
    plt.close()

    # Additional image: all DMS, Stability DMS and DMS of other function types side by side.
    # All panels keep the model order of the 'All DMS' panel.
    subsets = [
        ('All DMS', lambda dms_id: True),
        ('Stability DMS', lambda dms_id: function_types[dms_id] == 'Stability'),
        ('Other function types DMS', lambda dms_id: function_types[dms_id] != 'Stability'),
    ]

    # Last panel: mean over Stability DMS minus mean over other function type DMS, one bar per model
    fig, axes = plt.subplots(1, len(subsets) + 1, sharey=True, layout='constrained', figsize=(19, 5))

    subset_data = {}
    for ax, (subset_name, keep) in zip(axes, subsets):
        if ax is not axes[0]:
            ax.sharex(axes[0])
        subset_data[subset_name], n_dms = filter_dms(data, dms_ids, keep)
        ax.boxplot(subset_data[subset_name], tick_labels=model_ids, vert=False)
        style_x_axis(ax)
        ax.set_title(subset_name, loc='left')
        ax.set_xlabel(f"Spearman's rho (n = {n_dms} DMS)")

    diffs = mean_differences(subset_data['Stability DMS'], subset_data['Other function types DMS'])
    draw_diff_bars(axes[-1], diffs, 'Stability - Other')

    outfile = f'{script_folder}/spearmans_rho_boxplots_stability_split.png'

    plt.savefig(outfile)
    plt.clf()
    plt.cla()
    plt.close()

    # Third image: one row per function type with its DMS, the DMS of all other function types
    # and the difference of their means. Stability first, then the other types by number of DMS.
    type_counts = {}
    for dms_id in dms_ids:
        function_type = function_types[dms_id]
        type_counts[function_type] = type_counts.get(function_type, 0) + 1
    type_order = sorted(type_counts, key=lambda t: (t != 'Stability', -type_counts[t]))

    fig, axes = plt.subplots(len(type_order), 3, sharey=True, layout='constrained',
                             figsize=(15, 5 * len(type_order)))

    for row_axes, function_type in zip(axes, type_order):
        type_data, n_type = filter_dms(data, dms_ids, lambda dms_id: function_types[dms_id] == function_type)
        other_data, n_other = filter_dms(data, dms_ids, lambda dms_id: function_types[dms_id] != function_type)

        for ax, subset_data, subset_name, n_dms in ((row_axes[0], type_data, f'{function_type} DMS', n_type),
                                                     (row_axes[1], other_data, f'Other than {function_type} DMS', n_other)):
            if ax is not axes[0][0]:
                ax.sharex(axes[0][0])
            ax.boxplot(subset_data, tick_labels=model_ids, vert=False)
            style_x_axis(ax)
            ax.set_title(subset_name, loc='left')
            ax.set_xlabel(f"Spearman's rho (n = {n_dms} DMS)")

        if row_axes[2] is not axes[0][2]:
            row_axes[2].sharex(axes[0][2])
        draw_diff_bars(row_axes[2], mean_differences(type_data, other_data), f'{function_type} - Other')

    outfile = f'{script_folder}/spearmans_rho_boxplots_function_type_split.png'

    plt.savefig(outfile)
    plt.clf()
    plt.cla()
    plt.close()


if __name__ == '__main__':
    main()