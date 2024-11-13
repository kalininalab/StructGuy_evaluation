import os
import sys
from structguy.structguy_main import predict_main
from structguy.util import calc_protein_wise_corr
import multiprocessing
from sklearn.metrics import roc_auc_score

def test(conf_path, model_path, number_of_threads = 250):
    args =  [('-i', conf_path), ('-n', number_of_threads), ('-m', model_path), ('--verbosity', 0)]
    score, y_true, y_pred = predict_main(manual_args= args)
    return score, y_true, y_pred

def parse_predictions_table(filepath):
    f = open(filepath, 'r')
    lines = f.readlines()
    f.close()

    predicted_effect_dict = {}

    for line in lines[1:]:
        words = line[:-1].split()
        prot_id = words[0]
        aac= words[1]
        pred_eff = float(words[2])

        if not prot_id in predicted_effect_dict:
            predicted_effect_dict[prot_id] = {}

        predicted_effect_dict[prot_id][aac] = pred_eff

    return predicted_effect_dict

def parse_pg_clinvar(data_folder):
    true_effect_dict = {}
    for fn in os.listdir(data_folder):
        if fn[-4:] != '.csv':
            continue
        f= open(f'{data_folder}/{fn}', 'r')
        lines = f.readlines()
        f.close()


        for line in lines[1:]:
            words = line[:-1].split(',')
            refseq_prot_id = words[1]
            prot_id = f'ProteinGym_ClinVar_{refseq_prot_id}'

            aac = words[3]
            clinvar_label = words[5]

            if not prot_id in true_effect_dict:
                true_effect_dict[prot_id] = {}

            true_effect_dict[prot_id][aac] = clinvar_label

    return true_effect_dict



def main():
    script_path = os.path.abspath(sys.argv[0])

    script_folder = os.path.abspath(script_path.rsplit('/', 1)[0])
    os.chdir(script_folder)

    path_to_clinvar_folder = os.path.abspath(f'{script_folder}/../datasets/ProteinGym_ClinVar')

    path_to_structguy_predictions_on_clinvar = f'{path_to_clinvar_folder}/Output/pg_clinvar/predictions.tsv'

    if not os.path.isfile(path_to_structguy_predictions_on_clinvar):
        number_of_threads = multiprocessing.cpu_count() - 1
        conf_path = f'{path_to_clinvar_folder}/Output/pg_clinvar/pg_clinvar.structguy_project.conf'
        model_path = os.path.abspath(f'{script_folder}/../datasets/Goldstandard/Output/goldstandard/StructGuy_trained_on_goldstandard.dump')
        mean_roc_auc, y_true, y_pred = test(conf_path, model_path, number_of_threads = number_of_threads)
    else:
        predicted_effect_dict = parse_predictions_table(path_to_structguy_predictions_on_clinvar)
        true_effect_dict = parse_pg_clinvar(f'{path_to_clinvar_folder}/clinical_ProteinGym_substitutions')

        true_int_values = []
        pred_values = []
        sample_id_list = []
        for prot_id in true_effect_dict:
            for aac in true_effect_dict[prot_id]:
                label = true_effect_dict[prot_id][aac]
                if label == 'Benign':
                    int_value = 1
                else:
                    int_value = 0

                true_int_values.append(int_value)
                pred_values.append(predicted_effect_dict[prot_id][aac])
                sample_id_list.append((prot_id, aac))

        _, mean_roc_auc = calc_protein_wise_corr(true_int_values, pred_values, sample_id_list, roc_auc_score, mono_return_score_function = True)


    print(f'Average ROC AUC of StructGuy on ProteinGym Clinical Variants Track: {mean_roc_auc}')

if __name__ == '__main__':
    main()
