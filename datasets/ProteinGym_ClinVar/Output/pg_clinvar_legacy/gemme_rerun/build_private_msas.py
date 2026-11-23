# Private MSA folder for the legacy ClinVar run: real directories, symlinks to the shared MSA/PSIC files,
# with the gpw_close/gpw_distant GEMME outputs replaced by the rerun in dotless paths (gemme_rerun/run).
import os, sys
src = '/wibicomfs/STBS/alex/StructGuy_evaluation/datasets/ProteinGym_ClinVar/Output/pg_clinvar/msas'
rerun = '/wibicomfs/STBS/alex/StructGuy_evaluation/datasets/ProteinGym_ClinVar/Output/pg_clinvar_legacy/gemme_rerun/run'
dst = '/wibicomfs/STBS/alex/StructGuy_evaluation/datasets/ProteinGym_ClinVar/Output/pg_clinvar_legacy/msas'
os.makedirs(dst, exist_ok=True)
n_new = n_old = n_prot = 0
for prot in sorted(os.listdir(src)):
    sp = f'{src}/{prot}'
    if not os.path.isdir(sp):
        continue
    n_prot += 1
    dp = f'{dst}/{prot}'
    os.makedirs(dp, exist_ok=True)
    rp = f'{rerun}/{prot.replace(".", "_")}'
    for fn in os.listdir(sp):
        if os.path.isdir(f'{sp}/{fn}'):
            os.makedirs(f'{dp}/{fn}', exist_ok=True)
            new_files = set()
            if os.path.isdir(f'{rp}/{fn}'):
                # everything GEMME wrote; the dotless input fasta copy is left out
                new_files = {x for x in os.listdir(f'{rp}/{fn}') if not x.startswith('ProteinGym_ClinVar_')}
            for x in new_files:
                os.symlink(f'{rp}/{fn}/{x}', f'{dp}/{fn}/{x}'); n_new += 1
            for x in os.listdir(f'{sp}/{fn}'):
                if x not in new_files:
                    os.symlink(f'{sp}/{fn}/{x}', f'{dp}/{fn}/{x}'); n_old += 1
        else:
            os.symlink(f'{sp}/{fn}', f'{dp}/{fn}'); n_old += 1
print(f'proteins {n_prot}, links to rerun GEMME {n_new}, links to shared files {n_old}')
