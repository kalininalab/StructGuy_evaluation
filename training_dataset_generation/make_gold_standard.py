import sys
import os

import ssl
ssl._create_default_https_context = ssl._create_unverified_context
import urllib.request
from zipfile import ZipFile

from mavetools.client.client import LocalClient
from mavetools.models.ml_tools import MlDataset

#Constants that must be updated when ProteinGym changes
link_to_proteingym_substitutions_dataset = 'https://marks.hms.harvard.edu/proteingym/DMS_ProteinGym_substitutions.zip'
name_of_substitutions_reference_file = 'DMS_substitutions.csv'
link_to_subsitutions_reference_file = f'https://marks.hms.harvard.edu/proteingym/{name_of_substitutions_reference_file}'

#Link to download full MaveDB
link_to_mavedb_full_download = 'https://zenodo.org/records/11201737/files/mavedb-data.20240520.zip'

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

def fetch_mavedb(local_mavedb_instance_path, current_folder):
    if not os.path.isdir(local_mavedb_instance_path):
        os.makedirs(local_mavedb_instance_path)
    os.chdir(local_mavedb_instance_path)
    target_file = 'mavedb.zip'
    urllib.request.urlretrieve(link_to_mavedb_full_download, target_file)
    with ZipFile(target_file, 'r') as zObject:
        zObject.extractall(path = local_mavedb_instance_path)
    os.remove(target_file)
    os.chdir(current_folder)


def main():
    script_path = os.path.abspath(sys.argv[0])

    script_folder = os.path.abspath(script_path.rsplit('/', 1)[0])
    os.chdir(script_folder)

    local_mavedb_instance_path = os.path.abspath(f'{script_folder}/../datasets/MaveDB/')

    if not os.path.isdir(local_mavedb_instance_path):
        fetch_mavedb(local_mavedb_instance_path, script_folder)

    path_to_reference_file = os.path.abspath(f'{script_folder}/../datasets/ProteinGym/{name_of_substitutions_reference_file}')

    if not os.path.exists(path_to_reference_file):
        target_folder =  os.path.abspath(f'{script_folder}/../datasets/ProteinGym')
        fetch_proteingym(target_folder, script_folder)

    #Create a local client object
    client = LocalClient(local_mavedb_instance_path)

    #Search the database without any filters to retrieve the whole database
    experiment_dict = client.search_database()

    #Create the ML dataset object
    ml_dataset = MlDataset(experiment_dict)

    #Retrieve the scoretables
    ml_dataset.retrieve_data(client, verbosity = 0)

    #Add the ProteinGym database
    ml_dataset.load_protein_gym(path_to_reference_file)

    #Aggregate scoresets from same experiments
    ml_dataset.aggregate_scoresetdata(min_prot_size = 50, min_len_coverage = 0.4, std_filter = 0.25, verbosity = 0)

    #Scale all SAV effect scores
    ml_dataset.scale_all_savs(verbosity = 1)

    #Write the output
    goldstandard_folder_path = os.path.abspath(f'{script_folder}/../datasets/Goldstandard')
    if not os.path.isdir(goldstandard_folder_path):
        os.makedirs(goldstandard_folder_path)
    outfile = f'{goldstandard_folder_path}/goldstandard.fasta'
    unscaled_datafile = f'{goldstandard_folder_path}/unscaled_goldstandard.fasta'
    seq_file = f'{goldstandard_folder_path}/goldstandard_sequences.fasta'
    ml_dataset.write_scaled_sav_fasta(outfile, sequences_only_file = seq_file)
    ml_dataset.write_scaled_sav_fasta(unscaled_datafile, write_unscaled = True)

if __name__ == '__main__':
    main()