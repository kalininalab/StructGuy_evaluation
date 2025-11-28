import sys
import os
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt


def parse_gener_table(infile, split_str = None):
    f = open(infile, 'r')
    lines = f.readlines()
    f.close()

    data_dict = {}

    prot_nr_dict = {}

    for line in lines[1:]:
        words = line[:-1].split('\t')
        if words[0][0] == '=':
            continue
        seq_thresh_str, model_name, function_type, n_of_prots_str, rho_savs_str, rho_msavs_str, rho_total_str = words
        try:
            if split_str is None:
                seq_thresh = float(seq_thresh_str)
            else:
                if seq_thresh_str.count(split_str) < 1:
                    continue
                seq_thresh = float(seq_thresh_str.split(split_str)[0])
        except ValueError:
            continue
        try:
            rho_msavs = float(rho_msavs_str)
        except ValueError:
            rho_msavs = 0.
        try:
            rho_savs = float(rho_savs_str)
        except ValueError:
            rho_savs = 0.
        try:
            rho_total = float(rho_total_str)
        except ValueError:
            rho_total = 0.


        if model_name not in data_dict:
            data_dict[model_name] = {}
        if seq_thresh not in data_dict[model_name]:
            data_dict[model_name][seq_thresh] = {}
        data_dict[model_name][seq_thresh][function_type] = [rho_savs, rho_msavs, rho_total]

        if function_type == 'Total':
            if seq_thresh not in prot_nr_dict:
                prot_nr_dict[seq_thresh] = int(n_of_prots_str)

    return data_dict, prot_nr_dict

def plot_generalization(infile, outfile, title = '', data_num = 0, split_str=None, blacklist = []):
    data_dict, prot_nr_dict = parse_gener_table(infile, split_str=split_str)

    y_labels = {0: 'Mean Spearmans Rho', 2: 'Spearmans Rho SAVs + MSAVs'}

    fig, ax = plt.subplots()
    #fig.subplots_adjust(right=0.75)

    model_style_dict = {
        'TranceptEVE-L' : 'x-',
        'GEMME' : 'x-',
        'VespaG' : 'x-',
        'SaProt' : 'x-',
        'ESCOTT' : 'x-',
        'VenusREM' : 'x-',
        'ProSST': 'x-',
        'PoET': 'x-',
        'ESM1b': 'x-',
        'EVE': 'x-',
        'StructGuy ptt' : 's-',
        'StructGuy (strict)' : 's-'
    }

    model_name_dict = {'StructGuy ptt' : 'StructGuy'}

    for prot_id in blacklist:
        del model_style_dict[prot_id]

    seq_values = [0.35, 0.5, 0.95, 1.0]

    seq_value_dict ={
        0.35 : 1,
        0.5 : 2,
        0.95 : 3,
        1.0 : 4
    }

    x_ticks = [1,2,3,4]

    x_tick_prec = [
        '0-35%',
        '36-50%',
        '51-95%',
        '96-100%'
    ]
    x_tick_labels = []
    for index, seq_value in enumerate(seq_values):
        x_tick_labels.append(f'{x_tick_prec[index]}\n(N={prot_nr_dict[seq_value]})')

    ax.set_xticks(x_ticks)
    ax.set_xticklabels(x_tick_labels)

    N = 0
    for model in data_dict:
        if model not in model_style_dict:
            continue
        
        line_style = model_style_dict[model]
        N += 1
        x = []
        y = []
        for seq_thresh in data_dict[model]:
            x_value = seq_value_dict[seq_thresh]
            x.append(x_value)
            y.append(data_dict[model][seq_thresh]['Total'][data_num])

        if model in model_name_dict:
            label = model_name_dict[model]
        else:
            label = model


        plt.plot(x, y, line_style, label = label)

    

    ax.set_ylim([0.,1.19])

    plt.title(title)
    ax.set_xlabel('Sequence Similarity')
    ax.set_ylabel(y_labels[data_num])
    ax.legend(ncol=4, loc='upper left', fontsize = '7.5')

    fig.tight_layout()

    plt.savefig(outfile, dpi=1800)
    plt.clf()
    plt.cla()
    plt.close()

def main():
    script_path = os.path.abspath(sys.argv[0])
    script_folder = os.path.abspath(script_path.rsplit('/', 1)[0])

    evaluations_folder = os.path.abspath(f'{script_folder}/../evaluations/')

    infile = f'{evaluations_folder}/generalization_vs_unsupervised.tsv'
    outfile = f'{script_folder}/generalization_line_plot_savs.png'

    plot_generalization(infile, outfile, title = 'Performance on ProteinGym Subsets')


if __name__ == '__main__':
    main()