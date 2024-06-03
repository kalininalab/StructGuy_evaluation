import sys
import os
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


def main():
    script_path = os.path.abspath(sys.argv[0])
    print(script_path)
    script_folder = os.path.abspath(script_path.rsplit('/', 1)[0])
    print(script_folder)
    path_to_reference_file = os.path.abspath(f'{script_folder}/../datasets/ProteinGym/{name_of_substitutions_reference_file}')

    if not os.path.exists(path_to_reference_file):
        target_folder =  os.path.abspath(f'{script_folder}/../datasets/ProteinGym')
        fetch_proteingym(target_folder, script_folder)

if __name__ == '__main__':
    main()