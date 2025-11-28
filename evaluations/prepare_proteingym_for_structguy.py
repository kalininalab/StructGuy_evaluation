import sys
import os
import csv

import ssl
ssl._create_default_https_context = ssl._create_unverified_context
import urllib.request
from zipfile import ZipFile

#Constants that must be updated when ProteinGym changes
link_to_proteingym_substitutions_dataset = 'https://marks.hms.harvard.edu/proteingym/DMS_ProteinGym_substitutions.zip'
name_of_substitutions_reference_file = 'DMS_substitutions.csv'
link_to_subsitutions_reference_file = f'https://marks.hms.harvard.edu/proteingym/{name_of_substitutions_reference_file}'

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

def load_protein_gym_scores(path_to_dms_file):

    f = open(path_to_dms_file)
    lines = f.readlines()
    f.close()

    score_dict = {}

    for line in lines[1:]:
        words = line.split(',')
        aac = words[0].replace(':', ",")

        score = float(words[2])
        score_dict[aac] = score

    return score_dict

def main():
    script_path = os.path.abspath(sys.argv[0])

    script_folder = os.path.abspath(script_path.rsplit('/', 1)[0])
    os.chdir(script_folder)

    path_to_reference_file = os.path.abspath(f'{script_folder}/../datasets/ProteinGym/{name_of_substitutions_reference_file}')

    if not os.path.exists(path_to_reference_file):
        target_folder =  os.path.abspath(f'{script_folder}/../datasets/ProteinGym')
        fetch_proteingym(target_folder, script_folder)

    proteingym_folder = path_to_reference_file.rsplit('/',1)[0]

    f = open(path_to_reference_file, 'r')
    lines = f.readlines()
    f.close()

    outlines = []
    seq_map = {}


    for line in lines[1:]:
        words = [ '{}'.format(x) for x in list(csv.reader([line], delimiter=',', quotechar='"'))[0] ]

        dms_id = words[0]
        #if dms_id[0] != 'Q':
        #    continue
        dms_filename = words[1]
        wt_sequence = words[5]
        function_type = words[44]
        seq_map[dms_id] = wt_sequence
            
        outlines.append(f'>{dms_id} <function_type={function_type}\n')

        path_to_dms_file = f'{proteingym_folder}/DMS_ProteinGym_substitutions/{dms_filename}'
        score_dict = load_protein_gym_scores(path_to_dms_file)

        for aac in score_dict:
            score = score_dict[aac]
            outlines.append(f'<{aac} #effect:{score}\n')
        
        outlines.append(f'{wt_sequence}\n')

    pg_for_sg_folder = os.path.abspath(f'{script_folder}/../datasets/proteingym_substitutions_for_structguy')
    if not os.path.isdir(pg_for_sg_folder):
        os.makedirs(pg_for_sg_folder)

    outfile = f'{pg_for_sg_folder}/proteingym_substitutions.fasta'

    f = open(outfile,'w')
    f.write(''.join(outlines))
    f.close()


if __name__ == '__main__':
    main()