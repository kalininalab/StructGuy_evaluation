import sys
import os
import time
import multiprocessing
import csv
import ssl
ssl._create_default_https_context = ssl._create_unverified_context
import urllib.request
from zipfile import ZipFile

from scipy import stats
from structguy.structguy_main import build_model_main, predict_main
from structguy import structguy_main, learn, util as structguy_util
import structman.base_utils.ray_utils as ray_utils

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


def load_selected_feature_lines(path_to_feature_table, target_dms_ids):
    feature_lines_by_dms_id = {dms_id: {} for dms_id in target_dms_ids}
    f = open(path_to_feature_table, 'r')
    headline = f.readline()
    for line in f:
        dms_id, aac = line.split('\t', 2)[:2]
        if dms_id in feature_lines_by_dms_id:
            feature_lines_by_dms_id[dms_id][aac] = line
    f.close()
    return headline, feature_lines_by_dms_id

def write_feature_subset(headline, lines, outfile):
    f = open(outfile, 'w')
    f.write(headline)
    f.writelines(lines)
    f.close()

def base_model_short_name(path_to_model):
    model_filename = os.path.basename(path_to_model).split('.')[0]
    if 'trained_on_' in model_filename:
        return model_filename.split('trained_on_')[1]
    return model_filename

def refit_split_model(conf_path, hp_path, path_to_base_model, number_of_threads, preloaded_model=None):
    args = [('-i', conf_path), ('-n', number_of_threads), ('-m', path_to_base_model), ('--hp', hp_path), ('--gpu', 1), ('--verbosity', 0)]
    config, _ = structguy_main.parse_arguments(manual_args=args)
    config.produce_scatterplot = False
    ray_utils.ray_init(config, overwrite_logging_level=0, total_memory_quantile=0.74, num_gpus=config.multi_gpu)
    learn.refit_model(config, preloaded_model=preloaded_model)

def evaluate_split_model(conf_path, hp_path, path_to_model, number_of_threads, preloaded_model=None, outfolder_override=None):
    args = [('-i', conf_path), ('-n', number_of_threads), ('-m', path_to_model), ('--hp', hp_path), ('--verbosity', 0)]
    config, _ = structguy_main.parse_arguments(manual_args=args)
    config.predict_mode = True
    config.produce_scatterplot = False
    if outfolder_override is not None:
        if not os.path.isdir(outfolder_override):
            os.makedirs(outfolder_override)
        config.outfolder = outfolder_override
    ray_utils.ray_init(config, overwrite_logging_level=0)
    mean_spearman, y_true, y_pred, sample_id_list = learn.evaluate_dataset(config, preloaded_model=preloaded_model)
    return mean_spearman, y_true, y_pred, sample_id_list

def build_prediction_tuples(refit_sample_ids, refit_y_true, refit_y_pred, baseline_sample_ids, baseline_y_pred):
    baseline_pred_map = {}
    if baseline_sample_ids is not None:
        baseline_pred_map = dict(zip(baseline_sample_ids, baseline_y_pred))

    tuples = []
    for pos, sample_id in enumerate(refit_sample_ids):
        prot_id, aac = sample_id
        true_value = refit_y_true[pos]
        refit_pred = refit_y_pred[pos]
        baseline_pred = baseline_pred_map.get(sample_id)
        tuples.append((prot_id, aac, true_value, refit_pred, baseline_pred))
    return tuples

def parse_prediction_row(line):
    prot_id, aac, scheme, fold_id, true_value, refit_pred, baseline_pred = line.rstrip('\n').split('\t')
    fold_id = int(fold_id)
    true_value = float(true_value) if true_value != 'None' else None
    refit_pred = float(refit_pred) if refit_pred != 'None' else None
    baseline_pred = float(baseline_pred) if baseline_pred != 'None' else None
    return prot_id, aac, scheme, fold_id, true_value, refit_pred, baseline_pred

def record_sample_predictions(sample_predictions, scheme, prediction_tuples, fold_id):
    for prot_id, aac, true_value, refit_pred, baseline_pred in prediction_tuples:
        sample_predictions.setdefault((prot_id, aac), {})[scheme] = (fold_id, true_value, refit_pred, baseline_pred)

def pivot_prediction_rows(sample_predictions, binning_schemes):
    rows = []
    for (prot_id, aac), scheme_data in sample_predictions.items():
        true_value = None
        for scheme in binning_schemes:
            if scheme in scheme_data:
                true_value = scheme_data[scheme][1]
                break

        fields = [prot_id, aac, str(true_value)]
        for scheme in binning_schemes:
            if scheme in scheme_data:
                fold_id, _, refit_pred, baseline_pred = scheme_data[scheme]
                fields += [str(fold_id), str(refit_pred), str(baseline_pred)]
            else:
                fields += ['None', 'None', 'None']
        rows.append('\t'.join(fields) + '\n')
    return rows

def mean_of(values):
    filtered = [v for v in values if v is not None]
    if len(filtered) == 0:
        return None
    return sum(filtered) / len(filtered)

def stack_scheme_predictions(sample_predictions, scheme):
    true_values_refit, refit_preds = [], []
    true_values_baseline, baseline_preds = [], []
    for scheme_data in sample_predictions.values():
        if scheme not in scheme_data:
            continue
        _, true_value, refit_pred, baseline_pred = scheme_data[scheme]
        if refit_pred is not None:
            true_values_refit.append(true_value)
            refit_preds.append(refit_pred)
        if baseline_pred is not None:
            true_values_baseline.append(true_value)
            baseline_preds.append(baseline_pred)
    return true_values_refit, refit_preds, true_values_baseline, baseline_preds

def pooled_spearman(true_values, pred_values):
    if len(true_values) < 2:
        return None
    rho, _ = stats.spearmanr(true_values, pred_values)
    return rho

def parse_result_line(line):
    fields = line.rstrip('\n').split('\t')
    dms_id, scheme, fold_id, n_train, n_test = fields[:5]
    # Older cached result.tsv files (written before the baseline column was added) only have 6 fields.
    refit_rho = fields[5] if len(fields) > 5 else 'None'
    baseline_rho = fields[6] if len(fields) > 6 else 'None'
    refit_rho = float(refit_rho) if refit_rho != 'None' else None
    baseline_rho = float(baseline_rho) if baseline_rho != 'None' else None
    return dms_id, scheme, int(fold_id), int(n_train), int(n_test), refit_rho, baseline_rho

def main(path_to_base_model, n_dms_ids=None, overwrite=False, evaluate_baseline=True):
    # Legacy copy: fixed evaluations folder, legacy ProteinGym features and conf, outputs into benchmark_root.
    script_folder = '/wibicomfs/STBS/alex/StructGuy_evaluation/evaluations'

    path_to_cv_folds_folder = os.path.abspath(f'{script_folder}/../benchmarks/supervised/cv_folds_singles_substitutions')
    path_to_main_feature_table = os.path.abspath(f'{script_folder}/../datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217/proteingym_substitutions_legacy_217_structguy_features_processed.tsv')
    path_to_template_conf = os.path.abspath(f'{script_folder}/../datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217/proteingym_substitutions_legacy_217.structguy_project.conf')
    path_to_hyperparameters = os.path.abspath(f'{script_folder}/../configs_and_parameters/structguy_hyperparameters_for_goldstandard.conf')

    base_model_name = base_model_short_name(path_to_base_model)

    # Keyed by base model name so switching base models between runs can never silently
    # reuse a cached result.tsv that was refit from a different base model.
    benchmark_root = os.path.abspath(f'{script_folder}/../benchmarks/supervised/refit_cv_splits/{base_model_name}')
    if not os.path.isdir(benchmark_root):
        os.makedirs(benchmark_root)

    target_dms_ids = sorted(fn[:-4] for fn in os.listdir(path_to_cv_folds_folder) if fn.endswith('.csv'))
    if n_dms_ids is not None:
        target_dms_ids = target_dms_ids[:n_dms_ids]

    template_conf = parse_conf(path_to_template_conf)
    feature_table_headline, feature_lines_by_dms_id = load_selected_feature_lines(path_to_main_feature_table, set(target_dms_ids))

    number_of_threads = max(1, multiprocessing.cpu_count() - 1)

    # Loaded once and reused for every refit warm-start and every baseline evaluation,
    # instead of re-reading the same model dump from disk for each of the (up to) 15
    # splits per dataset.
    base_model = structguy_util.loadModel(path_to_base_model)

    binning_schemes = ['random', 'modulo', 'contiguous']

    summary_header = 'DMS ID\tBinning scheme\tFold\tN train\tN test\tSpearman rho (refit)\tSpearman rho (baseline)\n'
    summary_lines = [summary_header]

    aggregate_header = (
        'DMS ID\t'
        'Refit random rho\tRefit modulo rho\tRefit contiguous rho\tRefit overall mean\t'
        'Baseline random rho\tBaseline modulo rho\tBaseline contiguous rho\tBaseline overall mean\n'
    )
    aggregate_lines = [aggregate_header]
    aggregate_value_rows = []

    # Per-split cache format (unchanged, long format: one row per sample per split).
    split_predictions_header = 'Protein ID\tAAC\tBinning scheme\tFold\tTrue value\tPredicted value (refit)\tPredicted value (baseline)\n'

    # Final output format (wide: one row per sample, one column trio per binning scheme).
    pivoted_header_fields = ['Protein ID', 'AAC', 'True value']
    for scheme in binning_schemes:
        scheme_label = scheme.capitalize()
        pivoted_header_fields += [f'{scheme_label} fold', f'{scheme_label} predicted value (refit)', f'{scheme_label} predicted value (baseline)']
    prediction_lines = ['\t'.join(pivoted_header_fields) + '\n']

    # Claim mode (env SUPERVISED_CLAIM=1): several workers (one per GPU server) share the assays; a worker takes an assay
    # by creating {benchmark_root}/claims/<dms_id> (mkdir is atomic, also on NFS) and skips the assays other workers took.
    # A final run without claim mode reads every split from its cached result.tsv and writes the complete tables.
    claim_mode = os.environ.get('SUPERVISED_CLAIM') == '1'
    if claim_mode:
        os.makedirs(f'{benchmark_root}/claims', exist_ok=True)

    for dms_id in target_dms_ids:
        if claim_mode:
            try:
                os.mkdir(f'{benchmark_root}/claims/{dms_id}')
            except FileExistsError:
                continue
            with open(f'{benchmark_root}/claims/{dms_id}/host', 'w') as f:
                f.write(f'{os.uname().nodename} {time.strftime("%F %T")}\n')
        path_to_csv = f'{path_to_cv_folds_folder}/{dms_id}.csv'
        if not os.path.isfile(path_to_csv):
            print(f'No CV fold file found for {dms_id}, skipping')
            continue

        sample_feature_lines = feature_lines_by_dms_id.get(dms_id, {})
        if len(sample_feature_lines) == 0:
            print(f'No feature rows found for {dms_id} in the main feature table, skipping')
            continue

        f = open(path_to_csv, 'r', newline='')
        rows = list(csv.DictReader(f))
        f.close()

        sample_predictions = {}

        for scheme in binning_schemes:
            fold_column = f'fold_{scheme}_5'

            for fold_id in range(5):
                split_root = f'{benchmark_root}/{dms_id}/{scheme}/fold_{fold_id}'
                if not os.path.isdir(split_root):
                    os.makedirs(split_root)

                result_file = f'{split_root}/result.tsv'
                predictions_file = f'{split_root}/predictions.tsv'
                if os.path.isfile(result_file) and not overwrite:
                    f = open(result_file, 'r')
                    cached_line = f.readlines()[1]
                    f.close()
                    _, _, _, n_train, n_test, refit_rho, baseline_rho = parse_result_line(cached_line)
                    result_line = f'{dms_id}\t{scheme}\t{fold_id}\t{n_train}\t{n_test}\t{refit_rho}\t{baseline_rho}\n'
                    summary_lines.append(result_line)

                    if os.path.isfile(predictions_file):
                        f = open(predictions_file, 'r')
                        cached_pred_lines = f.readlines()[1:]
                        f.close()
                        for cached_pred_line in cached_pred_lines:
                            c_prot_id, c_aac, c_scheme, c_fold_id, c_true_value, c_refit_pred, c_baseline_pred = parse_prediction_row(cached_pred_line)
                            sample_predictions.setdefault((c_prot_id, c_aac), {})[c_scheme] = (c_fold_id, c_true_value, c_refit_pred, c_baseline_pred)
                    else:
                        print(f'No cached per-sample predictions for {dms_id} {scheme} fold {fold_id} (predates the predictions table); re-run with overwrite to backfill.')
                    continue

                train_aacs = [row['mutant'] for row in rows if int(row[fold_column]) != fold_id]
                test_aacs = [row['mutant'] for row in rows if int(row[fold_column]) == fold_id]

                train_lines = [sample_feature_lines[aac] for aac in train_aacs if aac in sample_feature_lines]
                test_lines = [sample_feature_lines[aac] for aac in test_aacs if aac in sample_feature_lines]

                if len(train_lines) == 0 or len(test_lines) == 0:
                    print(f'Skipping {dms_id} {scheme} fold {fold_id}: not enough samples with features (train={len(train_lines)}, test={len(test_lines)})')
                    continue

                write_feature_subset(feature_table_headline, train_lines, f'{split_root}/train_structguy_features_processed.tsv')
                write_feature_subset(feature_table_headline, test_lines, f'{split_root}/test_structguy_features_processed.tsv')

                write_conf(template_conf, split_root, 'train')
                write_conf(template_conf, split_root, 'test')

                train_conf_path = f'{split_root}/train.structguy_project.conf'
                test_conf_path = f'{split_root}/test.structguy_project.conf'

                refit_split_model(train_conf_path, path_to_hyperparameters, path_to_base_model, number_of_threads, preloaded_model=base_model)

                path_to_refit_model = f'{split_root}/StructGuy_refit_on_train_from_{base_model_name}.dump'

                refit_rho, refit_y_true, refit_y_pred, refit_sample_ids = evaluate_split_model(
                    test_conf_path, path_to_hyperparameters, path_to_refit_model, number_of_threads
                )

                baseline_rho = None
                baseline_y_pred = None
                baseline_sample_ids = None
                if evaluate_baseline:
                    baseline_rho, _, baseline_y_pred, baseline_sample_ids = evaluate_split_model(
                        test_conf_path, path_to_hyperparameters, path_to_base_model, number_of_threads,
                        preloaded_model=base_model, outfolder_override=f'{split_root}/baseline'
                    )

                result_line = f'{dms_id}\t{scheme}\t{fold_id}\t{len(train_lines)}\t{len(test_lines)}\t{refit_rho}\t{baseline_rho}\n'
                f = open(result_file, 'w')
                f.write(summary_header)
                f.write(result_line)
                f.close()

                split_prediction_tuples = build_prediction_tuples(
                    refit_sample_ids, refit_y_true, refit_y_pred, baseline_sample_ids, baseline_y_pred
                )
                split_prediction_rows = [
                    f'{prot_id}\t{aac}\t{scheme}\t{fold_id}\t{true_value}\t{refit_pred}\t{baseline_pred}\n'
                    for prot_id, aac, true_value, refit_pred, baseline_pred in split_prediction_tuples
                ]
                f = open(predictions_file, 'w')
                f.write(split_predictions_header)
                f.writelines(split_prediction_rows)
                f.close()
                record_sample_predictions(sample_predictions, scheme, split_prediction_tuples, fold_id)

                summary_lines.append(result_line)

                print(f'{dms_id} {scheme} fold {fold_id}: refit rho={refit_rho} baseline rho={baseline_rho} (train={len(train_lines)}, test={len(test_lines)})\n')

        prediction_lines.extend(pivot_prediction_rows(sample_predictions, binning_schemes))

        refit_scheme_rhos = []
        baseline_scheme_rhos = []
        for scheme in binning_schemes:
            true_refit, pred_refit, true_baseline, pred_baseline = stack_scheme_predictions(sample_predictions, scheme)
            refit_scheme_rhos.append(pooled_spearman(true_refit, pred_refit))
            baseline_scheme_rhos.append(pooled_spearman(true_baseline, pred_baseline))
        refit_overall_mean = mean_of(refit_scheme_rhos)
        baseline_overall_mean = mean_of(baseline_scheme_rhos)

        aggregate_fields = [dms_id] + refit_scheme_rhos + [refit_overall_mean] + baseline_scheme_rhos + [baseline_overall_mean]
        aggregate_lines.append('\t'.join(str(field) for field in aggregate_fields) + '\n')
        aggregate_value_rows.append(aggregate_fields[1:])

        print(f'{dms_id}: refit pooled scheme rhos (random/modulo/contiguous)={refit_scheme_rhos}, overall mean={refit_overall_mean}')
        print(f'{dms_id}: baseline pooled scheme rhos (random/modulo/contiguous)={baseline_scheme_rhos}, overall mean={baseline_overall_mean}')

    run_timestamp = time.strftime('%Y%m%d_%H%M%S')

    outfile = f'{benchmark_root}/supervised_refit_benchmark_{run_timestamp}.tsv'
    f = open(outfile, 'w')
    f.write(''.join(summary_lines))
    f.close()

    if len(aggregate_value_rows) > 0:
        average_fields = ['Average'] + [mean_of(column) for column in zip(*aggregate_value_rows)]
        aggregate_lines.append('\t'.join(str(field) for field in average_fields) + '\n')

    summary_outfile = f'{benchmark_root}/supervised_refit_benchmark_summary_{run_timestamp}.tsv'
    f = open(summary_outfile, 'w')
    f.write(''.join(aggregate_lines))
    f.close()

    predictions_outfile = f'{benchmark_root}/supervised_refit_predictions_{run_timestamp}.tsv'
    f = open(predictions_outfile, 'w')
    f.write(''.join(prediction_lines))
    f.close()

    print(f'Wrote summary of {len(summary_lines) - 1} splits to {outfile}')
    print(f'Wrote per-dataset scheme means to {summary_outfile}')
    print(f'Wrote per-sample predictions of {len(prediction_lines) - 1} samples to {predictions_outfile}')

if __name__ == '__main__':
    if len(sys.argv) < 2:
        print('Usage: python supervised_benchmark.py <path_to_base_model_dump> [n|all] [overwrite] [no_baseline]')
        sys.exit(1)

    path_to_base_model = os.path.abspath(sys.argv[1])
    dms_id_arg = sys.argv[2] if len(sys.argv) > 2 else 'all'
    n_dms_ids = None if dms_id_arg == 'all' else int(dms_id_arg)
    overwrite = 'overwrite' in sys.argv[3:]
    evaluate_baseline = 'no_baseline' not in sys.argv[3:]

    start_time = time.time()
    main(path_to_base_model, n_dms_ids=n_dms_ids, overwrite=overwrite, evaluate_baseline=evaluate_baseline)
    print(f'main() runtime: {time.time() - start_time:.2f} seconds')