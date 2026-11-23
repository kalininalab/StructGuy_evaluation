"""Prepare the GEMME rerun of ProteinGym ClinVar in folders without dots in their names.

GEMME (JET) gives a trace of 0 and all-zero scores when the MSA folder name contains a dot, which is the case for the
RefSeq IDs of ProteinGym ClinVar (e.g. ProteinGym_ClinVar_NP_000049.2). This copies every gpw_close/gpw_distant MSA of
the StructMAn output into run/<ID with '.' replaced by '_'>/<sub>/ and writes 48 chunk scripts, which run_all.sh runs in
the GEMME docker image. build_private_msas.py then builds the msas folder of pg_clinvar_legacy with these results.
"""
import os
import shutil

M = '/wibicomfs/STBS/alex/StructGuy_evaluation/datasets/ProteinGym_ClinVar/Output/pg_clinvar/msas'
W = '/wibicomfs/STBS/alex/StructGuy_evaluation/datasets/ProteinGym_ClinVar/Output/pg_clinvar_legacy/gemme_rerun/run'
N_CHUNKS = 48

os.makedirs(W, exist_ok=True)
jobs = []
for d in sorted(os.listdir(M)):
    if not d.startswith('ProteinGym_ClinVar_') or not os.path.isdir(f'{M}/{d}'):
        continue
    nd = d.replace('.', '_')
    for sub in ('gpw_close', 'gpw_distant'):
        src = f'{M}/{d}/{sub}/{d}_{sub}.fasta'
        if not os.path.isfile(src):
            continue
        os.makedirs(f'{W}/{nd}/{sub}', exist_ok=True)
        shutil.copyfile(src, f'{W}/{nd}/{sub}/{nd}_{sub}.fasta')
        jobs.append((nd, sub, os.path.getsize(src)))
print('jobs', len(jobs), 'proteins', len({j[0] for j in jobs}))

# Largest MSAs first, distributed round robin
jobs.sort(key=lambda x: -x[2])
chunks = [[] for _ in range(N_CHUNKS)]
for i, j in enumerate(jobs):
    chunks[i % N_CHUNKS].append(j)
for i, ch in enumerate(chunks):
    with open(f'{W}/gemme_chunk_{i}.sh', 'w') as f:
        for nd, sub, _ in ch:
            f.write(f'cd "{nd}/{sub}"\necho "{nd}/{sub}"\n'
                    f'python2.7 $GEMME_PATH/gemme.py "{nd}_{sub}.fasta" -r input -f "{nd}_{sub}.fasta"\ncd ../..\n')
    os.chmod(f'{W}/gemme_chunk_{i}.sh', 0o755)
