import sys
import os
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

from structguy.util import median

def parse_data_file(infile):
    f = open(infile)
    lines = f.readlines()
    f.close()

    model_dict = {
        'StructGuy ptt' : 'StructGuy',
        'StructGuy ot' : None
    }

    model_ids = lines[0][:-1].split('\t')[1:]
    data = []
    for index, model_id in enumerate(model_ids):
        data.append([])
        if model_id in model_dict:
            model_ids[index] = model_dict[model_id]

    for line in lines[1:]:
        corr_strs = line[:-1].split('\t')[1:]
        for model_index, corr_str in enumerate(corr_strs):
            data[model_index].append(float(corr_str))

    return model_ids, data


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

    evaluations_folder = os.path.abspath(f'{script_folder}/../evaluations/')

    data_file = f'{evaluations_folder}/model_dms_corr_matrix_0.35.tsv'

    model_ids, data = parse_data_file(data_file)

    model_ids, data = sort_by_median(model_ids, data)

    fig, ax = plt.subplots(layout='constrained')
    ax.set_xlabel("Spearman's rho")

    bplot = ax.boxplot(data,
                    tick_labels=model_ids, vert=False)  # will be used to label x-ticks

    #ax.tick_params('x', rotation='vertical')

    outfile = f'{script_folder}/spearmans_rho_boxplots_0.35.png'

    plt.savefig(outfile)
    plt.clf()
    plt.cla()
    plt.close()


if __name__ == '__main__':
    main()