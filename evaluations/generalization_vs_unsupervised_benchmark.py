import sys
import os
import csv
import gzip
from scipy import stats
from Bio import Align
import ssl
ssl._create_default_https_context = ssl._create_unverified_context
import urllib.request
from zipfile import ZipFile

#Constants that must be updated when ProteinGym changes

link_to_proteingym_unsupervised_benchmark_scores = 'https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/zero_shot_substitutions_scores.zip'
link_to_proteingym_substitutions_dataset = 'https://marks.hms.harvard.edu/proteingym/DMS_ProteinGym_substitutions.zip'
name_of_substitutions_reference_file = 'DMS_substitutions.csv'
link_to_subsitutions_reference_file = f'https://marks.hms.harvard.edu/proteingym/{name_of_substitutions_reference_file}'



proteingym_subs_benchmark_dict ={

#    'EVE': ('EVE', 'mutant', 'EVE_single'),
    'TranceptEVE-L': ('TranceptEVE/TranceptEVE_L', 'mutant', 'TranceptEVE_L'),
    'GEMME': ('GEMME', 'mutant', 'GEMME'),
#    'VESPA': ('VESPA', 'mutant', 'VESPA'),
#    'VESPAI': ('VESPAI', 'mutant', 'VESPAl'),
    'VespaG': ('VespaG', 'mutant', 'VespaG'),        
#    'CARP': ('CARP/carp_640M', 'mutant', 'CARP_640M'),
#    'DeepSequence': ('DeepSequence', 'mutant', 'DeepSequence_single'),
    'ESM1b': ('', '', 'ESM1b'),
#    'EVmutation': ('EVmutation', 'mutant', 'EVmutation'),
#    'MIF': ('MIF/mifst', 'mutant', 'MIF'),
#    'MSA_Transformer': ('MSA_Transformer', 'mutant', 'MSA_Transformer_single'),
#    'Progen2': ('Progen2/xlarge', 'mutant', 'Progen2_xlarge'),
#    'ProteinMPNN': ('ProteinMPNN', 'mutant', 'ProteinMPNN'),
#    'ProtSSN': ('ProtSSN', 'mutant', 'ProtSSN_ensemble'),
#    'RITA': ('RITA/xlarge', 'mutant', 'RITA_xl'),
#    'Wavenet' : ('Wavenet', 'mutant', 'Wavenet'),
    'VenusREM' : ('', '', 'VenusREM'),
    'ESCOTT' : ('', '', 'ESCOTT'),
#    'RSALOR' : ('', '', 'RSALOR'),
    'PoET' : ('', '', 'PoET'),
    'SaProt' : ('', '', 'SaProt_650M_AF2'),
    'EVE' : ('', '', 'EVE_single'),

#proteingym_subs_benchmark_dict ={
    'ProSST' : ('', '', 'ProSST-4096'),
#    'xTrimoPGLM' : ('', '', 'xTrimoPGLM-100B-int4'),    
}


def init_bp_aligner_class(open_gap_score = -10.0, extend_gap_score = -0.5, penalize_end_gaps = False):
    aligner = Align.PairwiseAligner()
    aligner.mode = 'global'
    aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = open_gap_score
    aligner.extend_gap_score = extend_gap_score
    if not penalize_end_gaps:
        aligner.target_end_gap_score = 0.0
        aligner.query_end_gap_score = 0.0
    return aligner

def call_biopython_alignment(target_seq, template_seq, aligner_class = None):
    if aligner_class is None:
        aligner_class = init_bp_aligner_class()
    alignments = aligner_class.align(target_seq, template_seq)
    target_aligned_sequence, template_aligned_sequence = alignments[0][0:2]
    return target_aligned_sequence, template_aligned_sequence

def getCovSI(full_length, target_seq, template_seq, count_gaps = False):
    if not count_gaps:
        target_length = len(target_seq.replace("-", ""))
        template_length = float((target_length - template_seq.count("-")))
    else:
        target_length = len(target_seq)
        template_length = len(template_seq)
    
    if template_length <= 0.:
        return None, None
    aln_length = template_length / float(full_length)
    i = 0
    identical = 0
    for res_a in target_seq:
        if i == len(template_seq):
            print(target_seq + '\n')
            print(template_seq)
        if template_seq[i] == res_a:
            identical += 1
        i += 1
    seq_id = float(identical) / template_length

    return (aln_length, seq_id)

def parseFasta(path):
    f = open(path, 'r')
    lines = f.read().split('\n')
    f.close()

    seq_map = {}
    n = 0

    for line in lines:
        if len(line) == 0:
            continue
        if line[0] == '>':
            entry_id = line[1:]
            
            seq_map[entry_id] = ''
            n += 1
        elif line[0] == '<':
            continue
        else:
            seq_map[entry_id] += line
            
    return seq_map

def calculate_sequence_identity_based_subsets(dataset_file_a, dataset_file_b, target_folder, old_pg_prots, dataset_label_a = 'ProteinGym', dataset_label_b = 'goldstandard', return_only_file_names = False, label_add = ''):

    thresholds = [0.35, 0.5, 0.95, 1.0]
    if not return_only_file_names:
        seq_map_a = parseFasta(dataset_file_a)
        seq_map_b = parseFasta(dataset_file_b)

        alc = init_bp_aligner_class()

        reduced_lists = {-1.0: []}
        reduced_lists_old = {-1.0: []}

        seq_id_map = {}

        for prot_id_a in seq_map_a:
            seq_id_map[prot_id_a] = {}
            max_seq_id = 0.
            for prot_id_b in seq_map_b:
                seq_a = seq_map_a[prot_id_a].replace('U', 'C').replace('O', 'K').replace('J', 'I')
                seq_b = seq_map_b[prot_id_b].replace('U', 'C').replace('O', 'K').replace('J', 'I')
                aligned_seq_a, aligned_seq_b = call_biopython_alignment(seq_a, seq_b, aligner_class = alc)
                _, seq_id = getCovSI(len(aligned_seq_a), aligned_seq_a, aligned_seq_b, count_gaps = True)

                seq_id_map[prot_id_a][prot_id_b] = seq_id

                if seq_id is not None:
                    if seq_id > max_seq_id:
                        max_seq_id = seq_id

            reduced_lists[-1.0].append(prot_id_a)
            reduced_lists_old[-1.0].append(prot_id_a)

            for threshold in thresholds:
                if threshold not in reduced_lists:
                    reduced_lists[threshold] = []
                    reduced_lists_old[threshold] = []
                if max_seq_id <= threshold:
                    reduced_lists[threshold].append(prot_id_a)
                    if prot_id_a in old_pg_prots:
                        reduced_lists_old[threshold].append(prot_id_a)
                    break

        #id_set_90 = set(reduced_lists[0.9])
        #similar_proteins = []
        #for prot_id in reduced_lists[1.0]:
        #    if prot_id in id_set_90:
        #        continue
        #    similar_proteins.append(prot_id)

        ordered_ids_a = list(seq_map_a.keys())
        ordered_ids_b = list(seq_map_b.keys())

        header_names = '\t'.join([x.split()[0] for x in ordered_ids_b])

        header = f'\t{header_names}\n'
        outlines = [header]
        for id_a in ordered_ids_a:
            value_strs = []
            for id_b in ordered_ids_b:
                value_strs.append(str(seq_id_map[id_a][id_b]))
            value_str = '\t'.join(value_strs)
            outlines.append(f'{id_a}\t{value_str}\n')

        f = open(f'{target_folder}/sequence_identity_matrix_{dataset_label_a}_{dataset_label_b}.tsv', 'w')
        f.write(''.join(outlines))
        f.close()

    file_dict = {}

    thresholds.append(-1.0)

    for threshold in thresholds:
        filename = f'{target_folder}/{dataset_label_a}_minus_{dataset_label_b}_sequence_identity_threshold_{int(threshold*100)}.txt'
        if not return_only_file_names:
            f = open(filename, 'w')
            f.write('\n'.join(reduced_lists[threshold]) + '\n')
            f.close()

        filename_old = f'{target_folder}/{dataset_label_a}_old_minus_{dataset_label_b}_sequence_identity_threshold_{int(threshold*100)}.txt'
        if not return_only_file_names:
            f = open(filename_old, 'w')
            f.write('\n'.join(reduced_lists_old[threshold]) + '\n')
            f.close()

        file_dict[f'{threshold}{label_add}'] = filename

    #filename = f'{target_folder}/{dataset_label_a}_minus_{dataset_label_b}_sequence_identity_threshold_greater_than_90.txt'
    #if not return_only_file_names:
    #    f = open(filename, 'w')
    #    f.write('\n'.join(similar_proteins) + '\n')
    #    f.close()
    #file_dict[f'gt90{label_add}'] = filename
    return file_dict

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

def download_proteingym_model_scores(target_folder, current_folder):
    if not os.path.isdir(target_folder):
        os.makedirs(target_folder)

    os.chdir(target_folder)
    target_file = 'zero_shot_substitutions_scores.zip'
    urllib.request.urlretrieve(link_to_proteingym_unsupervised_benchmark_scores, target_file)
    with ZipFile(target_file, 'r') as zObject:
        zObject.extractall(path = target_folder)
    os.remove(target_file)

    os.chdir(current_folder)
    

def parse_reduced_ids(reduced_set_file):

    f = open(reduced_set_file, 'r')
    lines = f.readlines()
    f.close()

    reduced_set_ids = set()
    for line in lines:
        try:
            reduced_set_ids.add(line[:-1].split()[0])
        except IndexError:
            pass

    return reduced_set_ids

def load_protein_gym_scores(path_to_dms_file):

    f = open(path_to_dms_file)
    lines = f.readlines()
    f.close()

    score_dict = {}

    for line in lines[1:]:
        words = line.split(',')
        aac = words[0]

        score = float(words[2])
        score_dict[aac] = score

    return score_dict

def parse_proteingym_true_values(path_to_reference_file):

    proteingym_folder = path_to_reference_file.rsplit('/',1)[0] + '/DMS_ProteinGym_substitutions'

    f = open(path_to_reference_file, 'r')
    lines = f.readlines()
    f.close()

    true_values_dict = {}

    for line in lines[1:]:
        words = [ '{}'.format(x) for x in list(csv.reader([line], delimiter=',', quotechar='"'))[0] ]

        dms_id = words[0]
        dms_filename = words[1]
        function_type = words[-1]
            
        path_to_dms_file = f'{proteingym_folder}/{dms_filename}'
        score_dict = load_protein_gym_scores(path_to_dms_file)

        if dms_id == 'Q6WV12_9MAXI_Somermeyer_2022':
            true_values_dict['Q6WV13_9MAXI_Somermeyer_2022'] = function_type, score_dict

        if dms_id == 'F7YBW8_MESOW_Ding_2023':
            true_values_dict['F7YBW7_MESOW_Ding_2023'] = function_type, score_dict

        if dms_id == 'PSAE_PICP2_Tsuboyama_2023_1PSE':
            true_values_dict['PSAE_SYNP2_Tsuboyama_2023_1PSE'] = function_type, score_dict

        true_values_dict[dms_id] = function_type, score_dict

    return true_values_dict

def calculate_alphamissense_performance(alphamissense_supplementary_table, true_values_dict):
    f = gzip.open(alphamissense_supplementary_table, 'rb')
    lines = f.readlines()
    lines = [line.decode('ascii') for line in lines]
    f.close()

    prot_wise_spearmans = {}
    print(f'Call of calculate_alphamissense_performance: {alphamissense_supplementary_table}')

    N = 0
    am_predictions = {}

    old_pg_prots = set()

    for line in lines[1:]:
        words = line[:-1].split(',')
        dms_id = words[0]

        old_pg_prots.add(dms_id)

        sav = words[2]
        am_pred_value = float(words[3])
        if dms_id not in am_predictions:
            am_predictions[dms_id] = {}
        am_predictions[dms_id][sav] = am_pred_value

    error_count = 0

    for dms_id in true_values_dict:
        if dms_id not in am_predictions:
            continue
        function_type, true_score_dict = true_values_dict[dms_id]
        if function_type not in prot_wise_spearmans:

            prot_wise_spearmans[function_type] = {}
        
        true_values = []
        true_sav_values = []
        true_msav_values = []
        predicted_values = []
        predicted_sav_values = []
        predicted_msav_values = []

        for mut_id in true_score_dict:
            
            N += 1
            try:
                predicted_effect = float(am_predictions[dms_id][mut_id])
            except:
                error_count += 1
                continue
            predicted_values.append(predicted_effect)
            true_values.append(true_score_dict[mut_id])
            if mut_id.count(':') > 0:
                predicted_msav_values.append(predicted_effect)
                true_msav_values.append(true_score_dict[mut_id])
            else:
                predicted_sav_values.append(predicted_effect)
                true_sav_values.append(true_score_dict[mut_id])                

        spear, _ = stats.spearmanr(true_values, predicted_values)
        sav_spear, _ = stats.spearmanr(true_sav_values, predicted_sav_values)

        if len(true_msav_values) > 2:
            msav_spear, _ = stats.spearmanr(true_msav_values, predicted_msav_values)

        else:
            msav_spear = None
        prot_wise_spearmans[function_type][dms_id] = (spear, sav_spear, msav_spear)
    

    return prot_wise_spearmans, old_pg_prots

def add_identical_sequence_aliases(score_dict, path_to_dataset_fasta, tagged_score_dict = None):

    """
    StructMAN merges input entries with identical sequences into one protein, so for such a group only one DMS id appears in the predictions.
    Lets every DMS id of the group point to the predictions of the represented DMS id, such that each assay gets evaluated against its own ground truth.
    """

    seq_map = parseFasta(path_to_dataset_fasta)

    seq_groups = {}
    function_types = {}
    for entry in seq_map:
        dms_id = entry.split()[0]
        if 'function_type=' in entry:
            function_types[dms_id] = entry.split('function_type=', 1)[1].split()[0]
        seq = seq_map[entry]
        if seq not in seq_groups:
            seq_groups[seq] = []
        seq_groups[seq].append(dms_id)

    n_aliases = 0

    # A merged protein whose input entries carry different function types gets one prediction per function type,
    # under the id '<represented DMS id>|function_type=<type>'. Every DMS id of the group takes the predictions of its own function type.
    if tagged_score_dict is not None and len(tagged_score_dict) > 0:
        n_tagged = 0
        for seq in seq_groups:
            for dms_id in seq_groups[seq]:
                if dms_id in score_dict or dms_id not in function_types:
                    continue
                for represented_id in seq_groups[seq]:
                    key = (represented_id, function_types[dms_id])
                    if key in tagged_score_dict:
                        score_dict[dms_id] = tagged_score_dict[key]
                        n_tagged += 1
                        break
        print(f'Assigned function type specific predictions to {n_tagged} DMS ids ({len(tagged_score_dict)} tagged prediction groups)')

    for seq in seq_groups:
        represented = [dms_id for dms_id in seq_groups[seq] if dms_id in score_dict]
        if len(represented) == 0:
            continue
        for dms_id in seq_groups[seq]:
            if dms_id not in score_dict:
                score_dict[dms_id] = score_dict[represented[0]]
                n_aliases += 1

    print(f'Added {n_aliases} identical sequence aliases to the StructGuy predictions')

def calculate_structguy_performance(structguy_predictions_file, true_values_dict, path_to_dataset_fasta = None):
    prot_wise_spearmans = {}
    print(f'Call of calculate_structguy_performance: {structguy_predictions_file}')
    label_dict = {}

    N = 0
    
    if structguy_predictions_file[-3:] == '.gz':
        f = gzip.open(structguy_predictions_file, 'r')
        lines = f.readlines()
        lines = [line.decode('ascii') for line in lines]
        f.close()
    else:
        f = open(structguy_predictions_file, 'r')
        lines = f.readlines()
        f.close()

    score_dict = {}
    tagged_score_dict = {}

    for line in lines[1:]:
        words = line.split('\t')
        dms_id = words[0]
        aac = words[1]

        score = float(words[2])
        if '|function_type=' in dms_id:
            dms_id, function_type_tag = dms_id.split('|function_type=', 1)
            target_dict = tagged_score_dict.setdefault((dms_id, function_type_tag), {})
        else:
            target_dict = score_dict.setdefault(dms_id, {})
        if aac in score_dict:
            print(f'Double AAC {aac} in {dms_id}')
        target_dict[aac] = score

    if path_to_dataset_fasta is not None:
        add_identical_sequence_aliases(score_dict, path_to_dataset_fasta, tagged_score_dict = tagged_score_dict)
    elif len(tagged_score_dict) > 0:
        print(f'Warning: {len(tagged_score_dict)} function type tagged prediction groups are ignored, since no dataset fasta is given')

    error_count = 0

    sav_score_dict = {}

    for dms_id in true_values_dict:
        if dms_id not in score_dict:
            continue
        function_type, true_score_dict = true_values_dict[dms_id]
        if function_type not in prot_wise_spearmans:
            prot_wise_spearmans[function_type] = {}
        
        true_values = []
        true_sav_values = []
        true_msav_values = []
        predicted_values = []
        predicted_sav_values = []
        predicted_msav_values = []

        sav_mut_ids = []

        sav_score_dict[dms_id] = {}

        for mut_id in true_score_dict:
            
            N += 1
            try:
                predicted_effect = float(score_dict[dms_id][mut_id])
            except:
                error_count += 1
                continue
            predicted_values.append(predicted_effect)
            true_values.append(true_score_dict[mut_id])
            if mut_id.count(':') > 0:
                predicted_msav_values.append(predicted_effect)
                true_msav_values.append(true_score_dict[mut_id])
            else:
                predicted_sav_values.append(predicted_effect)
                true_sav_values.append(true_score_dict[mut_id])     
                sav_mut_ids.append(mut_id)
                sav_score_dict[dms_id][mut_id] = predicted_effect

        spear, _ = stats.spearmanr(true_values, predicted_values)
        sav_spear, _ = stats.spearmanr(true_sav_values, predicted_sav_values)

        if sav_spear > 0:
            sign = 1.0
        else:
            sign = -1.0

        label_vector, pred_labels = categorize_predictions(true_sav_values, predicted_sav_values, sign)
        label_dict[dms_id] = {}
        for pos, mut_id in enumerate(sav_mut_ids):
            label_dict[dms_id][mut_id] = label_vector[pos], pred_labels[pos]

        if len(true_msav_values) > 2:
            msav_spear, _ = stats.spearmanr(true_msav_values, predicted_msav_values)

        else:
            msav_spear = None
        prot_wise_spearmans[function_type][dms_id] = (spear, sav_spear, msav_spear)

    return prot_wise_spearmans, label_dict, sav_score_dict

def rescale_scores(scores, sign):
    min_score = min(scores)
    max_score = max(scores)

    scaled_scores = []
    for score in scores:
        if sign == 1:
            scaled_score = (score - min_score) / (max_score - min_score)
        else:
            scaled_score = 1.0 - ((score - min_score) / (max_score - min_score))
        scaled_scores.append(scaled_score)
    return scaled_scores

def categorize_predictions(true_values, pred_values, sign):
    scaled_true_values = rescale_scores(true_values, 1.0)
    scaled_pred_values = rescale_scores(pred_values, sign)
    label_vector = []
    pred_labels = []
    for pos, sctv in enumerate(scaled_true_values):
        scpv = scaled_pred_values[pos]
        if scpv < 0.25:
            pred_labels.append('E')
        else:
            pred_labels.append('N')
        err = abs(sctv - scpv)
        if err < 0.25:
            label = 'Good True'
        elif err < 0.35:
            label = 'Ok True'
        elif err < 0.5:
            label = 'Ok False'
        else:
            label = 'Very False'
        label_vector.append(label)
    return label_vector, pred_labels

def calc_model_correlations(sav_score_dicts, outfile):
    model_id_list = list(sav_score_dicts.keys())
    for model_nr_1, model_id in enumerate(model_id_list):
        for model_nr_2, model_id_2 in enumerate(model_id_list):
            if model_nr_2 <= model_nr_1:
                continue
            spears = []
            for dms_id in sav_score_dicts[model_id]:
                score_list_a = []
                score_list_b = []
                for mut_id in sav_score_dicts[model_id][dms_id]:
                    score_list_a.append(sav_score_dicts[model_id][dms_id][mut_id])
                    score_list_b.append(sav_score_dicts[model_id_2][dms_id][mut_id])
                spear, _ = stats.spearmanr(score_list_a, score_list_b)
                spears.append(spear)
            mean_spear = sum(spears)/len(spears)

            print(f'{model_id} {model_id_2} {mean_spear=}')

def calculate_proteingym_performance(prot_wise_pred_folder, mutant_label, effect_label, true_values_dict):
    prot_wise_spearmans = {}
    print(f'Call of calculate_proteingym_performance: {prot_wise_pred_folder=} {mutant_label=} {effect_label=}')

    #print(true_values_dict.keys())

    label_dict = {}

    sav_score_dict = {}

    N = 0
    for prot_wise_pred_file in os.listdir(prot_wise_pred_folder):

        if prot_wise_pred_file[-4:] != '.csv':
            continue

        f = open(f'{prot_wise_pred_folder}/{prot_wise_pred_file}', 'r')
        lines = f.readlines()
        f.close()

        dms_id = prot_wise_pred_file.split('.')[0]

        true_values = []
        true_sav_values = []
        true_msav_values = []
        predicted_values = []
        predicted_sav_values = []
        predicted_msav_values = []

        sav_mut_ids = []

        headers = lines[0][:-1].split(',')
        for header_pos, header in enumerate(headers):
            if header == mutant_label:
                mutant_col = header_pos
            if header == effect_label:
                effect_col = header_pos

        try:
            function_type, score_dict = true_values_dict[dms_id]
        except KeyError:
            print(prot_wise_pred_file)
            sys.exit(1)

        if function_type not in prot_wise_spearmans:
            prot_wise_spearmans[function_type] = {}

        sav_score_dict[dms_id] = {}

        for line in lines[1:]:
            words = line[:-1].split(',')
            mut_id = words[mutant_col]

            N += 1
            predicted_effect = float(words[effect_col])
            predicted_values.append(predicted_effect)
            true_values.append(score_dict[mut_id])
            if mut_id.count(':') > 0:
                predicted_msav_values.append(predicted_effect)
                true_msav_values.append(score_dict[mut_id])
            else:
                predicted_sav_values.append(predicted_effect)
                true_sav_values.append(score_dict[mut_id])                
                sav_mut_ids.append(mut_id)

                sav_score_dict[dms_id][mut_id] = predicted_effect


        spear, _ = stats.spearmanr(true_values, predicted_values)
        sav_spear, _ = stats.spearmanr(true_sav_values, predicted_sav_values)

        if sav_spear > 0:
            sign = 1.0
        else:
            sign = -1.0

        label_vector, pred_labels = categorize_predictions(true_sav_values, predicted_sav_values, sign)
        label_dict[dms_id] = {}
        for pos, mut_id in enumerate(sav_mut_ids):
            label_dict[dms_id][mut_id] = label_vector[pos], pred_labels[pos]

        if len(true_msav_values) > 2:
            msav_spear, _ = stats.spearmanr(true_msav_values, predicted_msav_values)
        else:
            msav_spear = None

        prot_wise_spearmans[function_type][dms_id] = (spear, sav_spear, msav_spear)

        #print(f'{function_type=} {dms_id=} {spear=} {sav_spear}')

    return prot_wise_spearmans, label_dict, sav_score_dict


def create_model_mave_corr_matrix(model_performance_dict, outfile, sav_outfile):
    model_id_list = list(model_performance_dict.keys())
    model_tab_string = '\t'.join(model_id_list)
    header = f'\t{model_tab_string}\n'
    outlines = [header]
    sav_outlines = [header]
    dms_id_lists = {}
    for function_type in model_performance_dict[model_id_list[0]][0]:
        dms_id_lists[function_type] = list(model_performance_dict[model_id_list[0]][0][function_type].keys())

    line_precursors = []
    sav_line_precursors = []
    
    for model_id in model_performance_dict:
        line_count = 0
        for function_type in model_performance_dict[model_id][0]:
            for dms_id in dms_id_lists[function_type]:
                
                spear, sav_spear, msav_spear = model_performance_dict[model_id][0][function_type][dms_id]
                if len(line_precursors) == line_count:
                    line_precursors.append([dms_id])
                    sav_line_precursors.append([dms_id])
                line_precursors[line_count].append(str(spear))
                sav_line_precursors[line_count].append(str(sav_spear))
                line_count += 1
                
    for line_precursor in line_precursors:
        tab_string = '\t'.join(line_precursor)
        outlines.append(f'{tab_string}\n')

    f = open(outfile, 'w')
    f.write(''.join(outlines))
    f.close()

    for sav_line_precursor in sav_line_precursors:
            tab_string = '\t'.join(sav_line_precursor)
            sav_outlines.append(f'{tab_string}\n')
    
    f = open(sav_outfile, 'w')
    f.write(''.join(sav_outlines))
    f.close()

def main():
    script_path = os.path.abspath(sys.argv[0])

    script_folder = os.path.abspath(script_path.rsplit('/', 1)[0])
    os.chdir(script_folder)

    unsupervised_benchmark_folder = os.path.abspath(f'{script_folder}/../benchmarks/zeroshot/')

    if not os.path.isdir(unsupervised_benchmark_folder):
        download_proteingym_model_scores(unsupervised_benchmark_folder, script_folder)

    path_to_reference_file = os.path.abspath(f'{script_folder}/../datasets/ProteinGym/{name_of_substitutions_reference_file}')

    if not os.path.exists(path_to_reference_file):
        target_folder =  os.path.abspath(f'{script_folder}/../datasets/ProteinGym')
        fetch_proteingym(target_folder, script_folder)

    if len(sys.argv) > 1:
        structguy_predictions_file = sys.argv[1]
    else:
        structguy_predictions_file = os.path.abspath(f'{script_folder}/../datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions/predictions_by_goldstandard_strict_v5_df_ot.tsv')
        if not os.path.isfile(structguy_predictions_file):
            structguy_predictions_file = os.path.abspath(f'{script_folder}/../benchmarks/proteingym_substitutions_predicted_by_structguy.tsv.gz')

        #structguy_strict_predictions_file = os.path.abspath(f'{script_folder}/../datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions/predictions_by_goldstandard_strict_ot.tsv')
        #structguy_random_split_predictions_file = os.path.abspath(f'{script_folder}/../datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions/predictions_by_goldstandard_strict_random_split.tsv')



    alphamissense_supplementary_table = os.path.abspath(f'{script_folder}/../benchmarks/alphamissense/Supplementary_Data_S8_proteingym.csv.gz')

    true_values_dict = parse_proteingym_true_values(path_to_reference_file)
    model_performance_dict = {}
    sav_score_dicts = {}

    for model_name in proteingym_subs_benchmark_dict:
        folder_sub_path, mutant_label, effect_label = proteingym_subs_benchmark_dict[model_name]
        #prot_wise_pred_folder = f'{unsupervised_benchmark_folder}/{folder_sub_path}'
        mutant_label = 'mutant'

        prot_wise_spearmans, label_dict, sav_score_dict = calculate_proteingym_performance(unsupervised_benchmark_folder, mutant_label, effect_label, true_values_dict)

        model_performance_dict[model_name] = prot_wise_spearmans, label_dict
        sav_score_dicts[model_name] = sav_score_dict

    proteingym_dataset_fasta = os.path.abspath(f'{script_folder}/../datasets/proteingym_substitutions_for_structguy/proteingym_substitutions.fasta')
    structguy_protwise_spearmans, label_dict, sav_score_dict = calculate_structguy_performance(structguy_predictions_file, true_values_dict, path_to_dataset_fasta = proteingym_dataset_fasta)
    model_performance_dict['StructGuy'] = structguy_protwise_spearmans, label_dict
    sav_score_dicts['StructGuy'] = sav_score_dict

    #structguy_protwise_spearmans, label_dict, sav_score_dict = calculate_structguy_performance(structguy_strict_predictions_file, true_values_dict)
    #model_performance_dict['StructGuy ptt'] = structguy_protwise_spearmans, label_dict
    #sav_score_dicts['StructGuy'] = sav_score_dict

    calc_model_correlations(sav_score_dicts, os.path.abspath(f'{script_folder}/model_correlations.tsv'))

    #structguy_protwise_spearmans, label_dict = calculate_structguy_performance(structguy_random_split_predictions_file, true_values_dict)
    #model_performance_dict['StructGuy Random Split'] = structguy_protwise_spearmans, label_dict

    #alphamissense_protwise_spearmans, old_pg_prots = calculate_alphamissense_performance(alphamissense_supplementary_table, true_values_dict)

    """
    dataset_file_a = os.path.abspath(f'{script_folder}/../datasets/proteingym_substitutions_for_structguy/proteingym_substitutions.fasta')
    dataset_file_b = os.path.abspath(f'{script_folder}/../datasets/Goldstandard/Output/goldstandard/goldstandard.protein_sequences.fasta')

    subsets_folder = os.path.abspath(f'{script_folder}/proteingym_substitutions_subsets')
    if os.path.isdir(subsets_folder):
        return_only_file_names = True
    else:
        return_only_file_names = False
        os.makedirs(subsets_folder)

    #threshold_filename_dict = calculate_sequence_identity_based_subsets(dataset_file_a, dataset_file_b, subsets_folder, old_pg_prots, dataset_label_a = 'ProteinGym', dataset_label_b = 'goldstandard', return_only_file_names = return_only_file_names)

    dataset_file_b = os.path.abspath(f'{script_folder}/../datasets/Goldstandard/Output/goldstandard_strict/goldstandard_strict.protein_sequences.fasta')
    #threshold_filename_dict.update(calculate_sequence_identity_based_subsets(dataset_file_a, dataset_file_b, subsets_folder, old_pg_prots, dataset_label_a = 'ProteinGym', dataset_label_b = 'goldstandard_strict', return_only_file_names = return_only_file_names, label_add='_strict'))
    threshold_filename_dict = calculate_sequence_identity_based_subsets(dataset_file_a, dataset_file_b, subsets_folder, old_pg_prots, dataset_label_a = 'ProteinGym', dataset_label_b = 'goldstandard_strict', return_only_file_names = return_only_file_names)

    """
    
    outfile = os.path.abspath(f'{script_folder}/generalization_vs_unsupervised.tsv')

    outlines = ['Sequence Identity Threshold\tModel\tFunction Type\tNumber of Proteins\tRho SAVS\tRho MSAVs\tRho Total\n']

    create_model_mave_corr_matrix(model_performance_dict, os.path.abspath(f'{script_folder}/model_dms_corr_matrix.tsv'), os.path.abspath(f'{script_folder}/model_dms_sav_corr_matrix.tsv'))

    candidate_dict = {}
    correct_model_dict = {}

    model_id_of_interest = 'StructGuy'
    
    for model_id in model_performance_dict:
        spears = {}
        sav_spears = {}
        msav_spears = {}
        #print(f'{model_id}\n{model_performance_dict[model_id][1]}')
        
        if model_id != model_id_of_interest:
            for dms_id in model_performance_dict[model_id][1]:
                
                for mut_id in model_performance_dict[model_id][1][dms_id]:
                    label, pred_label = model_performance_dict[model_id][1][dms_id][mut_id]
                    if label == 'Very False' or label == 'Ok False':
                        if (dms_id, mut_id) not in correct_model_dict:
                            correct_model_dict[(dms_id, mut_id)] = []
                        if (dms_id, mut_id) not in candidate_dict:
                            candidate_dict[(dms_id, mut_id)] = 1
                        else:
                            candidate_dict[(dms_id, mut_id)] += 1
                    else:
                        if (dms_id, mut_id) not in candidate_dict:
                            candidate_dict[(dms_id, mut_id)] = 0
                            
                        if (dms_id, mut_id) not in correct_model_dict:
                            correct_model_dict[(dms_id, mut_id)] = [model_id]
                        else:
                            correct_model_dict[(dms_id, mut_id)].append(model_id)
        else:
            for dms_id in model_performance_dict[model_id][1]:
                
                for mut_id in model_performance_dict[model_id][1][dms_id]:
                    label, pred_label = model_performance_dict[model_id][1][dms_id][mut_id]
                    if label == 'Good True' and pred_label == 'E':
                        try:
                            candidate_dict[(dms_id, mut_id)] += 200
                        except KeyError:
                            candidate_dict[(dms_id, mut_id)] = 200
                    elif label == 'Good True':
                        try:
                            candidate_dict[(dms_id, mut_id)] += 100
                        except KeyError:
                            candidate_dict[(dms_id, mut_id)] = 100


        for function_type in model_performance_dict[model_id][0]:
            if function_type not in spears:
                spears[function_type] = []
                sav_spears[function_type] = []
                msav_spears[function_type] = []
            for dms_id in model_performance_dict[model_id][0][function_type]:
                
                
                if dms_id in model_performance_dict[model_id][0][function_type]:
                    spear, sav_spear, msav_spear = model_performance_dict[model_id][0][function_type][dms_id]
                    spears[function_type].append(spear)
                    if sav_spear is not None:
                        sav_spears[function_type].append(sav_spear)
                    if msav_spear is not None:
                        msav_spears[function_type].append(msav_spear)
        f_mean_spears = []
        f_mean_sav_spears = []
        f_mean_msav_spears = []
        total_number_of_proteins = 0
        for function_type in spears:
            f_spears = spears[function_type]
            f_sav_spears = sav_spears[function_type]
            f_msav_spears = msav_spears[function_type]
            if len(f_spears) > 0:
                f_mean_spear = sum(f_spears)/len(f_spears)
                f_mean_spears.append(f_mean_spear)
            else:
                f_mean_spear = None
            if len(f_sav_spears) > 0:
                f_mean_sav_spear = sum(f_sav_spears)/len(f_sav_spears)
                f_mean_sav_spears.append(f_mean_sav_spear)
            else:
                f_mean_sav_spear = None
            if len(f_msav_spears) > 0:
                f_mean_msav_spear = sum(f_msav_spears)/len(f_msav_spears)
                f_mean_msav_spears.append(f_mean_msav_spear)
            else:
                f_mean_msav_spear = None
            #print(f'Avg Spearmans {model_id} {function_type}: {f_mean_spear}, Only SAVS: {f_mean_sav_spear}, Only MSAVS: {f_mean_msav_spear}, Number of Proteins: {len(spears[function_type])}')
            outlines.append(f'\t{model_id}\t{function_type}\t{len(spears[function_type])}\t{f_mean_sav_spear}\t{f_mean_msav_spear}\t{f_mean_spear}\n')
            total_number_of_proteins += len(spears[function_type])
            

        if len(sav_spears) > 0:
            try:
                mean_sav_spear = abs(sum(f_mean_sav_spears)/len(f_mean_sav_spears))
            except ZeroDivisionError:
                mean_sav_spear = None
        else:
            mean_sav_spear = None
        if len(msav_spears) > 0:
            try:
                mean_msav_spear = abs(sum(f_mean_msav_spears)/len(f_mean_msav_spears))
            except ZeroDivisionError:
                mean_msav_spear = None
        else:
            mean_msav_spear = None

        try:
            total_rho = abs(sum(f_mean_spears)/len(f_mean_spears))
        except ZeroDivisionError:
            total_rho = None

        outlines.append(f'\t{model_id}\tTotal\t{total_number_of_proteins}\t{mean_sav_spear}\t{mean_msav_spear}\t{total_rho}\n')
        outlines.append(f'===========\t===========\t===========\t===========\t===========\t===========\t===========\n')
        #print(f'Avg Spearmans {model_id} total: {abs(sum(f_mean_spears)/len(f_mean_spears))}, Only SAVS: {mean_sav_spear}, Only MSAVS: {mean_msav_spear}, Number of Proteins: {total_number_of_proteins}')
    outlines.append(f'===========\t===========\t===========\t===========\t===========\t===========\t===========\n')
    outlines.append(f'===========\t===========\t===========\t===========\t===========\t===========\t===========\n')

    t1 = 100 + len(proteingym_subs_benchmark_dict) -2
    t2= 200 + len(proteingym_subs_benchmark_dict) -2

    for cand in candidate_dict:
        score = candidate_dict[cand]
        if (score > t1 and score < 150) or (score > t2):
            print(f'{cand} {score} {correct_model_dict[cand]}')

    f = open(outfile, 'w')
    f.write(''.join(outlines))
    f.close()

if __name__ == '__main__':
    main()