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
link_to_proteingym_unsupervised_benchmark_scores = 'https://marks.hms.harvard.edu/proteingym/zero_shot_substitutions_scores.zip'
link_to_proteingym_substitutions_dataset = 'https://marks.hms.harvard.edu/proteingym/DMS_ProteinGym_substitutions.zip'
name_of_substitutions_reference_file = 'DMS_substitutions.csv'
link_to_subsitutions_reference_file = f'https://marks.hms.harvard.edu/proteingym/{name_of_substitutions_reference_file}'


proteingym_subs_benchmark_dict ={
    'EVE': ('EVE', 'mutant', 'evol_indices_ensemble'),
    'TranceptEVE-L': ('TranceptEVE/TranceptEVE_L', 'mutant', 'avg_score'),
    'GEMME': ('GEMME', 'mutant', 'GEMME_score'),
    'VESPA': ('VESPA', 'mutant', 'VESPA'),
    'CARP': ('CARP/carp_640M', 'mutant', 'carp_640M_score'),
    'DeepSequence': ('DeepSequence', 'mutant', 'evol_indices_ensemble'),
    'ESM-IF1': ('ESM-IF1', 'mutant', 'esmif1_ll'),
    'EVmutation': ('EVmutation', 'mutant', 'prediction_independent'),
    'MIF': ('MIF/mifst', 'mutant', 'mifst_score'),
    'MSA_Transformer': ('MSA_Transformer', 'mutant', 'esm_msa1b_t12_100M_UR50S_ensemble'),
    'Progen2': ('Progen2/xlarge', 'mutant', 'Progen2_score'),
    'ProteinMPNN': ('ProteinMPNN', 'mutant', 'pmpnn_ll'),
    'ProtSSN': ('ProtSSN', 'mutant', 'ProtSSN_ensemble'),
    'RITA': ('RITA/xlarge', 'mutant', 'RITA_score'),
    'Wavenet' : ('Wavenet', 'mutant', 'Wavenet_prediction')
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

def calculate_sequence_identity_based_subsets(dataset_file_a, dataset_file_b, target_folder, dataset_label_a = 'ProteinGym', dataset_label_b = 'goldstandard', return_only_file_names = False):

    thresholds = [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
    if not return_only_file_names:
        seq_map_a = parseFasta(dataset_file_a)
        seq_map_b = parseFasta(dataset_file_b)

        alc = init_bp_aligner_class()

        reduced_lists = {}
        for prot_id_a in seq_map_a:

            max_seq_id = 0.
            for prot_id_b in seq_map_b:
                seq_a = seq_map_a[prot_id_a]
                seq_b = seq_map_b[prot_id_b]
                aligned_seq_a, aligned_seq_b = call_biopython_alignment(seq_a, seq_b, aligner_class = alc)
                _, seq_id = getCovSI(len(aligned_seq_a), aligned_seq_a, aligned_seq_b, count_gaps = True)

                if seq_id > max_seq_id:
                    max_seq_id = seq_id

            for threshold in thresholds:
                if threshold not in reduced_lists:
                    reduced_lists[threshold] = []
                if max_seq_id <= threshold:
                    reduced_lists[threshold].append(prot_id_a)

    file_dict = {}

    for threshold in thresholds:
        filename = f'{target_folder}/{dataset_label_a}_minus_{dataset_label_b}_sequence_identity_threshold_{int(threshold*100)}.txt'
        if not return_only_file_names:
            f = open(filename, 'w')
            f.write('\n'.join(reduced_lists[threshold]) + '\n')
            f.close()

        file_dict[threshold] = filename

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
        reduced_set_ids.add(line[:-1])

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

    proteingym_folder = path_to_reference_file.rsplit('/',1)[0]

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

def calculate_structguy_performance(structguy_predictions_file, true_values_dict):
    prot_wise_spearmans = {}
    print(f'Call of calculate_structguy_performance: {structguy_predictions_file}')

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

    for line in lines[1:]:
        words = line.split('\t')
        dms_id = words[0]
        aac = words[1]

        score = float(words[2])
        if aac in score_dict:
            print(f'Double AAC {aac} in {dms_id}')
        if dms_id not in score_dict:
            score_dict[dms_id] = {}
        score_dict[dms_id][aac] = score


    error_count = 0

    for dms_id in true_values_dict:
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

        spear, _ = stats.spearmanr(true_values, predicted_values)
        sav_spear, _ = stats.spearmanr(true_sav_values, predicted_sav_values)

        if len(true_msav_values) > 2:
            msav_spear, _ = stats.spearmanr(true_msav_values, predicted_msav_values)

        else:
            msav_spear = None
        prot_wise_spearmans[function_type][dms_id] = (spear, sav_spear, msav_spear)

    return prot_wise_spearmans

def calculate_proteingym_performance(prot_wise_pred_folder, mutant_label, effect_label, true_values_dict):
    prot_wise_spearmans = {}
    print(f'Call of calculate_proteingym_performance: {prot_wise_pred_folder} {mutant_label} {effect_label}')

    N = 0
    for prot_wise_pred_file in os.listdir(prot_wise_pred_folder):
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

        headers = lines[0][:-1].split(',')
        for header_pos, header in enumerate(headers):
            if header == mutant_label:
                mutant_col = header_pos
            if header == effect_label:
                effect_col = header_pos

        function_type, score_dict = true_values_dict[dms_id]

        if function_type not in prot_wise_spearmans:
            prot_wise_spearmans[function_type] = {}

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

        spear, _ = stats.spearmanr(true_values, predicted_values)
        sav_spear, _ = stats.spearmanr(true_sav_values, predicted_sav_values)

        if len(true_msav_values) > 2:
            msav_spear, _ = stats.spearmanr(true_msav_values, predicted_msav_values)
        else:
            msav_spear = None

        prot_wise_spearmans[function_type][dms_id] = (spear, sav_spear, msav_spear)

    return prot_wise_spearmans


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
        structguy_predictions_file = os.path.abspath(f'{script_folder}/../datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions/predictions.tsv')
        if not os.path.isfile(structguy_predictions_file):
            structguy_predictions_file = os.path.abspath(f'{script_folder}/../benchmarks/proteingym_substitutions_predicted_by_structguy.tsv.gz')


    alphamissense_supplementary_table = os.path.abspath(f'{script_folder}/../benchmarks/alphamissense/Supplementary_Data_S8_proteingym.csv.gz')

    true_values_dict = parse_proteingym_true_values(path_to_reference_file)
    model_performance_dict = {}

    for model_name in proteingym_subs_benchmark_dict:
        folder_sub_path, mutant_label, effect_label = proteingym_subs_benchmark_dict[model_name]
        prot_wise_pred_folder = f'{unsupervised_benchmark_folder}/{folder_sub_path}'

        prot_wise_spearmans = calculate_proteingym_performance(prot_wise_pred_folder, mutant_label, effect_label, true_values_dict)

        model_performance_dict[model_name] = prot_wise_spearmans

    structguy_protwise_spearmans = calculate_structguy_performance(structguy_predictions_file, true_values_dict)
    model_performance_dict['StructGuy'] = structguy_protwise_spearmans

    alphamissense_protwise_spearmans, old_pg_prots = calculate_alphamissense_performance(alphamissense_supplementary_table, true_values_dict)

    dataset_file_a = os.path.abspath(f'{script_folder}/../datasets/proteingym_substitutions_for_structguy/proteingym_substitutions.fasta')
    dataset_file_b = os.path.abspath(f'{script_folder}/../datasets/Goldstandard/goldstandard_sequences.fasta')

    subsets_folder = os.path.abspath(f'{script_folder}/proteingym_substitutions_subsets')
    if os.path.isdir(subsets_folder):
        return_only_file_names = True
    else:
        return_only_file_names = False
        os.makedirs(subsets_folder)

    threshold_filename_dict = calculate_sequence_identity_based_subsets(dataset_file_a, dataset_file_b, subsets_folder, dataset_label_a = 'ProteinGym', dataset_label_b = 'goldstandard', return_only_file_names = return_only_file_names)

    outfiles = [(os.path.abspath(f'{script_folder}/generalization_vs_unsupervised.tsv'), False),
                (os.path.abspath(f'{script_folder}/generalization_vs_unsupervised_old_pg.tsv'), True)]

    for outfile, old_pg in outfiles:
        outlines = ['Sequence Identity Threshold\tModel\tFunction Type\tNumber of Proteins\tRho SAVS\tRho MSAVs\tRho Total\n']
        for sequence_id_threshold in threshold_filename_dict:
            protein_id_file = threshold_filename_dict[sequence_id_threshold]
            #print(f'Calculating performance on {protein_id_file}')
            protein_ids = parse_reduced_ids(protein_id_file)
            if old_pg:
                model_performance_dict['AlphaMissense'] = alphamissense_protwise_spearmans

            for model_id in model_performance_dict:
                spears = {}
                sav_spears = {}
                msav_spears = {}
                for function_type in model_performance_dict[model_id]:
                    if function_type not in spears:
                        spears[function_type] = []
                        sav_spears[function_type] = []
                        msav_spears[function_type] = []
                    for dms_id in model_performance_dict[model_id][function_type]:
                        if dms_id not in protein_ids:
                            continue
                        if old_pg:
                            if dms_id not in old_pg_prots:
                                continue
                        if dms_id in model_performance_dict[model_id][function_type]:
                            spear, sav_spear, msav_spear = model_performance_dict[model_id][function_type][dms_id]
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
                    outlines.append(f'{sequence_id_threshold}\t{model_id}\t{function_type}\t{len(spears[function_type])}\t{f_mean_sav_spear}\t{f_mean_msav_spear}\t{f_mean_spear}\n')
                    total_number_of_proteins += len(spears[function_type])
                    

                if len(sav_spears) > 0:
                    mean_sav_spear = abs(sum(f_mean_sav_spears)/len(f_mean_sav_spears))
                else:
                    mean_sav_spear = None
                if len(msav_spears) > 0:
                    mean_msav_spear = abs(sum(f_mean_msav_spears)/len(f_mean_msav_spears))
                else:
                    mean_msav_spear = None

                outlines.append(f'{sequence_id_threshold}\t{model_id}\tTotal\t{total_number_of_proteins}\t{mean_sav_spear}\t{mean_msav_spear}\t{abs(sum(f_mean_spears)/len(f_mean_spears))}\n')
                outlines.append(f'===========\t===========\t===========\t===========\t===========\t===========\t===========\n')
                #print(f'Avg Spearmans {model_id} total: {abs(sum(f_mean_spears)/len(f_mean_spears))}, Only SAVS: {mean_sav_spear}, Only MSAVS: {mean_msav_spear}, Number of Proteins: {total_number_of_proteins}')
            outlines.append(f'===========\t===========\t===========\t===========\t===========\t===========\t===========\n')
            outlines.append(f'===========\t===========\t===========\t===========\t===========\t===========\t===========\n')
        f = open(outfile, 'w')
        f.write(''.join(outlines))
        f.close()

if __name__ == '__main__':
    main()