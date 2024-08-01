import sys
import os
import csv

import ssl
ssl._create_default_https_context = ssl._create_unverified_context
import urllib.request
from zipfile import ZipFile

#Constants that must be updated when ProteinGym changes
link_to_proteingym_clinvar_dataset = 'https://marks.hms.harvard.edu/proteingym/clinical_ProteinGym_substitutions.zip'


def fetch_clinvar(target_folder, current_folder):
    if not os.path.isdir(target_folder):
        os.makedirs(target_folder)

    os.chdir(target_folder)
    target_file = 'clinical_ProteinGym_substitutions.zip'
    urllib.request.urlretrieve(link_to_proteingym_clinvar_dataset, target_file)
    with ZipFile(target_file, 'r') as zObject:
        zObject.extractall(path = target_folder)
    os.remove(target_file)

    os.chdir(current_folder)

def main():
    script_path = os.path.abspath(sys.argv[0])

    script_folder = os.path.abspath(script_path.rsplit('/', 1)[0])
    os.chdir(script_folder)

    path_to_clinvar_folder = os.path.abspath(f'{script_folder}/../datasets/ProteinGym_ClinVar')
    data_folder = f'{path_to_clinvar_folder}/clinical_ProteinGym_substitutions'
    
    if not os.path.isdir(data_folder):
        os.makedirs(data_folder)
        fetch_clinvar(data_folder, script_folder)

    outlines = []
    fasta_lines = []

    for fn in os.listdir(data_folder):
        if fn[-4:] != '.csv':
            continue
        f= open(f'{data_folder}/{fn}', 'r')
        lines = f.readlines()
        f.close()

        wt_seq = None
        new_file = True

        for line in lines[1:]:
            words = line[:-1].split(',')
            refseq_prot_id = words[1]
            wt_seq = words[2]

            aac = words[3]
            clinvar_label = words[5]

            if new_file:
                fasta_lines.append(f'>ProteinGym_ClinVar_{refseq_prot_id}\n')
                new_file = False
            fasta_lines.append(f'<{aac} label:{clinvar_label}\n')

            outlines.append(f'{refseq_prot_id}\t{aac}\tlabel:{clinvar_label}\n')

        fasta_lines.append(f'{wt_seq}\n')

    f = open(f'{path_to_clinvar_folder}/pg_clinvar.smlf', 'w')
    f.write(''.join(outlines))
    f.close()

    f = open(f'{path_to_clinvar_folder}/pg_clinvar.fasta', 'w')
    f.write(''.join(fasta_lines))
    f.close()


if __name__ == '__main__':
    main()
