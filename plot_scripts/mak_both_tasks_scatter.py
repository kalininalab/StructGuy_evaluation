import os
import sys
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

data_table = [
        ['Model Name', 'Model Type', 'Average AUC', 'Trained on ClinVar', 'Meta trained on ClinVar', 'Trained on Clinical Outcome'],
        ['PoET', 'Unsupervised', 0.92, False, False, False],
        ['TranceptEVE-L', 'Unsupervised', 0.92, False, False, False],
        ['GEMME', 'Unsupervised', 0.919, False, False, False],
        ['EVE', 'Unsupervised', 0.917, False, False, False],
        ['ESM1b', 'Unsupervised', 0.892, False, False, False],
        ['StructGuy', 'Supervised', 0.861, False, False, False],

    ]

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

def main():
    script_path = os.path.abspath(sys.argv[0])
    script_folder = os.path.abspath(script_path.rsplit('/', 1)[0])

    evaluations_folder = os.path.abspath(f'{script_folder}/../evaluations/')

    spear_file = f'{evaluations_folder}/generalization_vs_unsupervised.tsv'
    
    data_dict, prot_nr_dict = parse_gener_table(spear_file)

    fig, ax = plt.subplots()

    colors = ['b', 'c', 'y', 'm', 'r', 'g']

    model_names = []
    plts = []

    for index, row in enumerate(data_table[1:]):
        model_name = row[0]
        model_names.append(model_name)

        x = [row[2]]

        if model_name == 'StructGuy':
            model_name = 'StructGuy ptt'

        y = [data_dict[model_name][0.35]['Total'][0]]

        plts.append(plt.scatter(x,y, color = colors[index]))

        
    plt.legend(plts, model_names)

    ax.set_xlabel('Protein-wise mean AUC')
    ax.set_ylabel("Spearman's rho")

    outfile = f'{script_folder}/both_tasks_scatter.png'

    fig.tight_layout()

    plt.savefig(outfile, dpi=1800)
    plt.clf()
    plt.cla()
    plt.close()


if __name__ == '__main__':
    main()