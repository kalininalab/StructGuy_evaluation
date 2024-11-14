import sys
import os
import multiprocessing
import csv
import ssl
ssl._create_default_https_context = ssl._create_unverified_context
import urllib.request
from zipfile import ZipFile

from scipy import stats
from structguy.structguy_main import build_model_main, predict_main

#Constants that must be updated when ProteinGym changes
link_to_proteingym_substitutions_dataset = 'https://marks.hms.harvard.edu/proteingym/DMS_ProteinGym_substitutions.zip'
name_of_substitutions_reference_file = 'DMS_substitutions.csv'
link_to_subsitutions_reference_file = f'https://marks.hms.harvard.edu/proteingym/{name_of_substitutions_reference_file}'
link_to_pg_supervised_split = 'https://marks.hms.harvard.edu/proteingym/cv_folds_singles_substitutions.zip'
link_to_pg_supervised_benchmark = 'https://marks.hms.harvard.edu/proteingym/DMS_supervised_substitutions_scores.csv'


def fetch_proteingym(target_folder, current_folder):
    if not os.path.isdir(target_folder):
        os.makedirs(target_folder)

    os.chdir(target_folder)
    target_file = 'proteigym_substitutions.zip'
    urllib.request.urlretrieve(link_to_proteingym_substitutions_dataset, target_file)
    with ZipFile(target_file, 'r') as zObject:
        zObject.extractall(path = target_folder)
    os.remove(target_file)

    urllib.request.urlretrieve(link_to_subsitutions_reference_file, name_of_substitutions_reference_file)

    os.chdir(current_folder)

def fetch_pg_supervised_splits(target_folder, current_folder):
    if not os.path.isdir(target_folder):
        os.makedirs(target_folder)

    os.chdir(target_folder)
    target_file = 'cv_folds_singles_substitutions.zip'
    urllib.request.urlretrieve(link_to_pg_supervised_split, target_file)
    with ZipFile(target_file, 'r') as zObject:
        zObject.extractall(path = target_folder)
    os.remove(target_file)

    os.chdir(current_folder)

def fetch_pg_supervised_benchmark(target_folder, current_folder):
    if not os.path.isdir(target_folder):
        os.makedirs(target_folder)

    os.chdir(target_folder)
    target_file = 'DMS_supervised_substitutions_scores.csv'
    urllib.request.urlretrieve(link_to_pg_supervised_benchmark, target_file)

    os.chdir(current_folder)
    return f'{target_folder}/{target_file}'

def parse_main_feature_table(path_to_main_feature_table, by_dms_id_only = False):
    f = open(path_to_main_feature_table, 'r')
    lines = f.readlines()
    f.close()

    headline = lines[0]

    sample_line_dict = {}
    for line in lines[1:]:
        words = line.split('\t')
        dms_id = words[0]
        aac = words[1]
        if by_dms_id_only:
            if dms_id not in sample_line_dict:
                sample_line_dict[dms_id] = []
            sample_line_dict[dms_id].append(line)
        else:
            if dms_id not in sample_line_dict:
                sample_line_dict[dms_id] = {}
            sample_line_dict[dms_id][aac] = line

    return headline, sample_line_dict

def parse_prediction_table(path_to_prediction_table):
    f = open(path_to_prediction_table, 'r')
    lines = f.readlines()
    f.close()

    prediction_dict = {}

    for line in lines[1:]:
        words = line[:-1].split('\t')
        dms_id = words[0]
        aac = words[1]
        pred_effect_str = words[2]

        if not dms_id in prediction_dict:
            prediction_dict[dms_id] = {}

        prediction_dict[dms_id][aac] = pred_effect_str

    return prediction_dict

def parse_conf(filepath):
    f = open(filepath, 'r')
    lines = f.readlines()
    f.close()
    conf = {}
    for line in lines:
        opt, arg = line[:-1].split(' = ')
        conf[opt] = arg
    return conf

def write_conf(template_conf, target_folder, dataset_id, label_add = '', target_value_label = None):
    outlines = []
    for opt in template_conf:
        if opt == 'Path_to_dataset_file':
            outlines.append(f'{opt} = {target_folder}/{dataset_id}.fasta\n')
        elif opt == 'Path_to_multi_savs_table':
            continue
        elif opt == 'Path_to_structman_features_file':
            continue
        elif opt == 'Path_to_sequence_file':
            continue
        elif opt == 'outfolder':
            outlines.append(f'{opt} = {target_folder}\n')
        elif opt == 'dataset_name':
            outlines.append(f'{opt} = {dataset_id}\n')
        elif opt == 'path_to_features_file':
            continue
        elif opt == 'target_values' and target_value_label is not None:
            outlines.append(f'{opt} = {target_value_label}\n')
        elif opt == 'path_to_processed_features_file':
            outlines.append(f'{opt} = {target_folder}/{label_add}{dataset_id}_structguy_features_processed.tsv\n')
        else:
            outlines.append(f'{opt} = {template_conf[opt]}\n')

    outfile = f'{target_folder}/{label_add}{dataset_id}.structguy_project.conf'
    f = open(outfile, 'w')
    f.write(''.join(outlines))
    f.close()

def write_enhanced_features_list(path_to_features_list, path_to_enhanced_features_list):
    f = open(path_to_features_list, 'r')
    lines = f.readlines()
    f.close()

    outlines = lines
    outlines.append('StructGuy_prediction\t0.0\n')

    f = open(path_to_enhanced_features_list, 'w')
    f.write(''.join(lines))
    f.close()

def rescale_effects(effects, pred_effects):
    min_e = min(effects)
    max_e = max(effects)
    delta = max_e - min_e
    if delta == 0:
        return effects
    rho, _ = stats.spearmanr(effects, pred_effects)

    scaled_effs = []
    for eff in effects:
        if rho >= 0:
            scaled_eff = (eff - min_e) / delta
        else:
            scaled_eff = 1.0 - ((eff - min_e) / delta)
        scaled_effs.append(scaled_eff)

    return scaled_effs

    

def parse_subs_file(dms_id, filepath, outfolder, wt_seq, feature_table_headline, feature_table_sample_line_dict, template_conf, prediction_dict, goldstandard_feature_dict, gsf_header):
    f = open(filepath, 'r')
    lines = f.readlines()
    f.close()

    headline = f'>{dms_id}\n'
    
    effects = []
    pred_effects = []
    r_bin_lines = []
    m_bin_lines = []
    c_bin_lines = []
    t_bin_lines = []
    for line in lines[1:]:
        words = line[:-1].split(',')
        aac = words[0]
        effect = float(words[2])
        pred_eff = float(prediction_dict[dms_id][aac])
        effects.append(effect)
        pred_effects.append(pred_eff)

        random_bin = words[4]
        modulo_bin = words[5]
        t_modulo_bin = int(modulo_bin) + 5
        contiguous_bin = words[6]
        t_contiguous_bin = int(contiguous_bin) + 10

        r_bin_lines.append(f'{dms_id}\t{aac}\t{random_bin}\n')
        m_bin_lines.append(f'{dms_id}\t{aac}\t{modulo_bin}\n')
        c_bin_lines.append(f'{dms_id}\t{aac}\t{contiguous_bin}\n')

        t_bin_lines.append(f'{dms_id}\t{aac}\t{random_bin}\n')
        t_bin_lines.append(f'{dms_id}\t{aac}\t{t_modulo_bin}\n')
        t_bin_lines.append(f'{dms_id}\t{aac}\t{t_contiguous_bin}\n')

    target_folder = f'{outfolder}/{dms_id}/'

    if not os.path.isdir (target_folder):
        os.makedirs(target_folder)

    random_split_file = f'{target_folder}/random_splits.tsv'
    modulo_split_file = f'{target_folder}/modulo_splits.tsv'
    contiguous_split_file = f'{target_folder}/contiguous_splits.tsv'
    triple_split_file = f'{target_folder}/triple_splits.tsv'

    f = open(random_split_file, 'w')
    f.write(''.join(r_bin_lines))
    f.close()

    f = open(modulo_split_file, 'w')
    f.write(''.join(m_bin_lines))
    f.close()

    f = open(contiguous_split_file, 'w')
    f.write(''.join(c_bin_lines))
    f.close()    

    f = open(triple_split_file, 'w')
    f.write(''.join(c_bin_lines))
    f.close()    

    rescaled_effects = rescale_effects(effects, pred_effects)

    support_features_file = f'{target_folder}/gold_standandard_without_{dms_id}_structguy_features_processed.tsv'
    support_feature_lines = [gsf_header]

    for d_id in goldstandard_feature_dict:
        if dms_id == d_id:
            continue
        support_feature_lines += goldstandard_feature_dict[d_id]

    f = open(support_features_file, 'w')
    f.write(''.join(support_feature_lines))
    f.close()
        
    infile_lines = [headline]
    feature_table_lines = [feature_table_headline]

    for line_number, line in enumerate(lines[1:]):
        words = line[:-1].split(',')
        aac = words[0]
        #mut_seq = words[1]
        effect = words[2]
        scaled_effect = rescaled_effects[line_number]
        random_bin = int(words[4])
        modulo_bin = int(words[5])
        contiguous_bin = int(words[6])
        
        outline = f'<{aac} #scaled_effect:{scaled_effect}\n'
        feat_line_words = feature_table_sample_line_dict[dms_id][aac].split('\t')
        feat_line_a = '\t'.join(feat_line_words[:2])
        feat_line_b = '\t'.join(feat_line_words[4:])

        feat_line = f'{feat_line_a}\t{scaled_effect}\t#scaled_effect:{scaled_effect}\t{feat_line_b}'

        infile_lines.append(outline)
        feature_table_lines.append(feat_line)
    infile_lines.append(f'{wt_seq}\n')

    
    infile_path = f'{target_folder}/{dms_id}.fasta'
    f = open(infile_path, 'w')
    f.write(''.join(infile_lines))
    f.close()
    
    feature_file_path = f'{target_folder}/{dms_id}_structguy_features_processed.tsv'
    
    f = open(feature_file_path, 'w')
    f.write(''.join(feature_table_lines))
    f.close()

    write_conf(template_conf, target_folder, dms_id, target_value_label = '#scaled_effect')

def prepare_supervised_splits(path_to_reference_file, path_to_supervised_folder, script_folder):
    fetch_pg_supervised_splits(path_to_supervised_folder, script_folder)

    f = open(path_to_reference_file, 'r')
    lines = f.readlines()
    f.close()

    path_to_main_feature_table = os.path.abspath(f'{script_folder}/../datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions/proteingym_substitutions_structguy_features_processed.tsv')
    path_to_template_conf = os.path.abspath(f'{script_folder}/../datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions/proteingym_substitutions.structguy_project.conf')
    path_to_prediction_table = os.path.abspath(f'{script_folder}/../datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions/predictions.tsv')

    outlines = []
    full_outlines = []
    fasta_lines = []

    seq_map = {}
    feature_table_headline, feature_table_sample_line_dict = parse_main_feature_table(path_to_main_feature_table)
    template_conf = parse_conf(path_to_template_conf)
    prediction_dict = parse_prediction_table(path_to_prediction_table)

    path_to_goldstandard_features = os.path.abspath(f'{script_folder}/../datasets/Goldstandard/Output/goldstandard/goldstandard_structguy_features_processed.tsv')
    gsf_header, goldstandard_feature_dict = parse_main_feature_table(path_to_goldstandard_features, by_dms_id_only = True)

    for line in lines[1:]:
        words = [ '{}'.format(x) for x in list(csv.reader([line], delimiter=',', quotechar='"'))[0] ]

        dms_id = words[0]
        dms_filename = words[1]
        wt_sequence = words[5]
        seq_map[dms_id] = wt_sequence
            
        outlines.append(f'>{dms_id}\n')
        full_outlines.append(f'>{dms_id}\n')
        fasta_lines.append(f'>{dms_id}\n')

        path_to_supervised_file = f'{path_to_supervised_folder}/substitutions_singles/{dms_filename}'

        parse_subs_file(dms_id, path_to_supervised_file, path_to_supervised_folder, wt_sequence, feature_table_headline, feature_table_sample_line_dict, template_conf, prediction_dict, goldstandard_feature_dict, gsf_header)

def train(conf_path, hp_path, feature_list_path, number_of_threads = 250):
    args = [('-i', conf_path), ('-n', number_of_threads), ('--nocv', None), ('--nohpo', None), ('--feats', feature_list_path), ('--hp', hp_path), ('--verbosity', 0)]

    build_model_main(manual_args = args)

def test(conf_path, model_path, number_of_threads = 250):
    args =  [('-i', conf_path), ('-n', number_of_threads), ('-m', model_path), ('--verbosity', 0)]
    score, y_true, y_pred = predict_main(manual_args= args)
    return score, y_true, y_pred

def evaluate(conf_path, path_to_hyperparameters, path_to_features_list, split_file, support_features_file = None, number_of_threads = 250):
    args = [('-i', conf_path), ('-n', number_of_threads), ('--nohpo', None), ('--feats', path_to_features_list), ('--hp', path_to_hyperparameters), ('--splits', split_file), ('--verbosity', 0), ('--skip_final_model', None)]
    #args = [('-i', conf_path), ('-n', number_of_threads), ('--nohpo', None), ('--hp', path_to_hyperparameters), ('--splits', split_file), ('--verbosity', 0), ('--skip_final_model', None)]
    if support_features_file is not None:
        args.append(('--support_features', support_features_file))

    out_tuple = build_model_main(manual_args = args)
    return out_tuple

def predict_supervised_splits(script_folder, path_to_reference_file, path_to_supervised_folder, outtable_file):
    path_to_hyperparameters = os.path.abspath(f'{script_folder}/../configs_and_parameters/structguy_hyperparameters_for_goldstandard.conf')
    path_to_features_list = os.path.abspath(f'{script_folder}/../datasets/Goldstandard/Output/goldstandard/goldstandard_filtered_features.tsv')

    number_of_threads = multiprocessing.cpu_count() - 1

    f = open(path_to_reference_file, 'r')
    lines = f.readlines()
    f.close()

    split_names = ['random', 'modulo', 'contiguous']

    results_dict = {}
    function_type_dict = {}
    for line in lines[1:]:
        words = [ '{}'.format(x) for x in list(csv.reader([line], delimiter=',', quotechar='"'))[0] ]

        dms_id = words[0]
        #if dms_id != 'KCNJ2_MOUSE_Coyote-Maestas_2022_function':
        #    continue
        function_type = words[-1]

        function_type_dict[dms_id] = function_type

        if dms_id not in results_dict:
            results_dict[dms_id] = {}

        target_folder = f'{path_to_supervised_folder}/{dms_id}'

        for split_name in split_names:
            
            split_file = f'{target_folder}/{split_name}_splits.tsv'

            conf_path = f'{target_folder}/{dms_id}.structguy_project.conf'

            out_tuple= evaluate(conf_path, path_to_hyperparameters, path_to_features_list, split_file, number_of_threads = number_of_threads)
            if out_tuple is None:
                spear = None
                cum_spear = None
            else:
                cum_spear, spear = out_tuple

            results_dict[dms_id][split_name] = cum_spear
            print(f'Rho for {dms_id} {split_name} split: {cum_spear}')

    outlines = ['DMS ID\tFunction Type\tRandom\tModulo\tContiguous\n']
    for dms_id in results_dict:
        words = [dms_id, function_type_dict[dms_id]]
        for split_name in split_names:
            score = results_dict[dms_id][split_name]
            words.append(str(score))
        
        joined_words = "\t".join(words)
        outlines.append(f'{joined_words}\n')

    f = open(outtable_file, 'w')
    f.write(''.join(outlines))
    f.close()


def parse_pg_supervised_benchmark(benchmark_file):
    translation_dict = {
        'A0A140D2T1_ZIKV_Sourisseau_growth_2019' : 'A0A140D2T1_ZIKV_Sourisseau_2019',
        'A4D664_9INFA_Soh_CCL141_2019' : 'A4D664_9INFA_Soh_2019',
        'AMFR_HUMAN_Rocklin_2023_4G3O' : 'AMFR_HUMAN_Tsuboyama_2023_4G3O',
        'ARGR_ECOLI_Rocklin_2023_1AOY' : 'ARGR_ECOLI_Tsuboyama_2023_1AOY',
        'BBC1_YEAST_Rocklin_2023_1TG0' : 'BBC1_YEAST_Tsuboyama_2023_1TG0',
        'BCHB_CHLTE_Rocklin_2023_2KRU' : 'BCHB_CHLTE_Tsuboyama_2023_2KRU',
        'CAPSD_AAV2S_Sinai_substitutions_2021' : 'CAPSD_AAV2S_Sinai_2021',
        'CP2C9_HUMAN_Amorosi_abundance_2021' : 'CP2C9_HUMAN_Amorosi_2021_abundance',
        'CP2C9_HUMAN_Amorosi_activity_2021' : 'CP2C9_HUMAN_Amorosi_2021_activity',
        'DYR_ECOLI_Thompson_plusLon_2019' : 'DYR_ECOLI_Thompson_2019',
        'GCN4_YEAST_Staller_induction_2018' : 'GCN4_YEAST_Staller_2018',
        'HXK4_HUMAN_Gersing_2022' : 'HXK4_HUMAN_Gersing_2022_activity',
        'B3VI55_LIPST_Klesmith_2015' : 'LGK_LIPST_Klesmith_2015',
        'MTH3_HAEAE_Rockah-Shmuel_2015' : 'MTH3_HAEAE_RockahShmuel_2015',
        'NRAM_I33A0_Jiang_standard_2016' : 'NRAM_I33A0_Jiang_2016',
        'P53_HUMAN_Giacomelli_NULL_Etoposide_2018' : 'P53_HUMAN_Giacomelli_2018_Null_Etoposide',
        'P53_HUMAN_Giacomelli_NULL_Nutlin_2018' : 'P53_HUMAN_Giacomelli_2018_Null_Nutlin',
        'P53_HUMAN_Giacomelli_WT_Nutlin_2018' : 'P53_HUMAN_Giacomelli_2018_WT_Nutlin',
        'R1AB_SARS2_Flynn_growth_2022' : 'R1AB_SARS2_Flynn_2022',
        'RL401_YEAST_Mavor_2016' : 'RL40A_YEAST_Mavor_2016',
        'RL401_YEAST_Roscoe_2013' : 'RL40A_YEAST_Roscoe_2013',
        'RL401_YEAST_Roscoe_2014' : 'RL40A_YEAST_Roscoe_2014',
        'SPIKE_SARS2_Starr_bind_2020' : 'SPIKE_SARS2_Starr_2020_binding',
        'SPIKE_SARS2_Starr_expr_2020' : 'SPIKE_SARS2_Starr_2020_expression',
        'SRC_HUMAN_Ahler_CD_2019' : 'SRC_HUMAN_Ahler_2019',
        'TPOR_HUMAN_Bridgford_S505N_2020' : 'TPOR_HUMAN_Bridgford_2020',
        'VKOR1_HUMAN_Chiasson_abundance_2020' : 'VKOR1_HUMAN_Chiasson_2020_abundance',
        'VKOR1_HUMAN_Chiasson_activity_2020' : 'VKOR1_HUMAN_Chiasson_2020_activity'
    }

    f = open(benchmark_file, 'r')
    lines = f.readlines()
    f.close()

    performance_dict = {}

    for line in lines[1:]:
        words = line[:-1].split(',')
        model_name = words[0]
        dms_id = words[5].replace('Rocklin', 'Tsuboyama')
        if dms_id in translation_dict:
            dms_id = translation_dict[dms_id]
        fold_type = words[8][5:-2]
        rho = float(words[39])

        if model_name not in performance_dict:
            performance_dict[model_name] = {}
        if dms_id not in performance_dict[model_name]:
            performance_dict[model_name][dms_id] = {}
        performance_dict[model_name][dms_id][fold_type] = rho

    return performance_dict

def parse_outtable(path_to_table):

    f = open(path_to_table, 'r')
    lines = f.readlines()
    f.close()

    structguy_performance_dict = {}

    for line in lines[1:]:
        words = line[:-1].split('\t')
        dms_id = words[0]
        random_rho = float(words[2])
        modulo_rho = float(words[3])
        cont_rho  = float(words[4])

        structguy_performance_dict[dms_id] = {}
        structguy_performance_dict[dms_id]['random'] = random_rho
        structguy_performance_dict[dms_id]['modulo'] = modulo_rho
        structguy_performance_dict[dms_id]['contiguous'] = cont_rho

    return structguy_performance_dict


def main(overwrite):
    script_path = os.path.abspath(sys.argv[0])

    script_folder = os.path.abspath(script_path.rsplit('/', 1)[0])
    os.chdir(script_folder)

    path_to_reference_file = os.path.abspath(f'{script_folder}/../datasets/ProteinGym/{name_of_substitutions_reference_file}')

    if not os.path.exists(path_to_reference_file):
        target_folder =  os.path.abspath(f'{script_folder}/../datasets/ProteinGym')
        fetch_proteingym(target_folder, script_folder)

    path_to_supervised_folder = os.path.abspath(f'{script_folder}/../datasets/ProteinGym/supervised_splits')

    if not os.path.isdir(path_to_supervised_folder):
        os.makedirs(path_to_supervised_folder)
        
        prepare_supervised_splits(path_to_reference_file, path_to_supervised_folder, script_folder)


    outtable_file = 'supervised_evaluation.tsv'

    if not os.path.isfile(outtable_file) or overwrite:
        predict_supervised_splits(script_folder, path_to_reference_file, path_to_supervised_folder, outtable_file)

    pg_supervised_benchmark_folder = os.path.abspath(f'{script_folder}/../benchmarks/supervised')
    if not os.path.isdir(pg_supervised_benchmark_folder):
        os.makedirs(pg_supervised_benchmark_folder)
        pg_supervised_benchmark_file = fetch_pg_supervised_benchmark(pg_supervised_benchmark_folder, script_folder)
    else:
        pg_supervised_benchmark_file = f'{pg_supervised_benchmark_folder}/DMS_supervised_substitutions_scores.csv'

    performance_dicts = parse_pg_supervised_benchmark(pg_supervised_benchmark_file)
    structguy_performance_dict = parse_outtable(outtable_file)

    model_ids = list(performance_dicts.keys())

    headers = ['DMS Id', 'StructGuy']
    headers += model_ids
    header = '\t'.join(headers)
    headline = f'{header}\n'
    outlines = [headline]

    for dms_id in structguy_performance_dict:
        words = [dms_id]
        sg_mean_rho = sum(structguy_performance_dict[dms_id].values())/3.
        words.append(str(sg_mean_rho))
        for model_id in model_ids:
            #print(model_id)
            mean_rho = sum(performance_dicts[model_id][dms_id].values())/3.
            words.append(str(mean_rho))

        line = '\t'.join(words)

        outlines.append(f'{line}\n')

    outfile = 'supervised_benchmark_mean_rhos.tsv'
    
    f = open(outfile, 'w')
    f.write(''.join(outlines))
    f.close()

if __name__ == '__main__':
    if len(sys.argv) > 1:
        overwrite = sys.argv[1] == 'overwrite'
    else:
        overwrite = False
    main(overwrite)