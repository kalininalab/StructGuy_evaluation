# StructGuy Evaluation Repository

## Legacy release `legacy-oct12-v1`

The joined release `legacy-oct12-v1` reproduces the StructGuy model with the code state of 12 October 2026, trained on
the goldstandard `goldstandard_strict_v5_2_df`, and its benchmarks: ProteinGym zero-shot, ProteinGym supervised (refit on
the random, modulo and contiguous splits) and ProteinGym clinical substitutions. The same tag marks the matching commits in
the three repositories:

| Repository | Tag | Content |
|---|---|---|
| [StructMAn](https://github.com/kalininalab/StructMAn) | `legacy-oct12-v1` | StructMAn 3.0.0 (also tagged `3.0.0`) |
| [structguy](https://github.com/kalininalab/structguy) | `legacy-oct12-v1` | StructGuy 1.0.2 (branch `legacy_oct12`) |
| [StructGuy_evaluation](https://github.com/kalininalab/StructGuy_evaluation) | `legacy-oct12-v1` | This branch (`legacy-oct12`) |

### Results

| Benchmark | StructGuy legacy-oct12-v1 |
|---|---|
| ProteinGym zero-shot, mean Spearman over 217 assays | 0.5018 (median 0.5056) |
| ProteinGym supervised refit, mean Spearman over 217 assays | 0.5166 (random 0.5760, modulo 0.5049, contiguous 0.4690) |
| Zero-shot baseline on the same folds | 0.4957 |
| ProteinGym clinical substitutions, mean protein-wise ROC AUC (2,525 proteins) | 0.8796 (pooled 0.8808) |

Per-assay values: `datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217/legacy217_vs_current_per_dms.tsv`
(zero-shot, next to the newer StructGuy models and the ProteinGym zero-shot models) and
`benchmarks/supervised/refit_cv_splits/goldstandard_strict_v5_2_df_legacy_ot/supervised_refit_benchmark_summary_20261123_022135.tsv`
(supervised). The figures are in `plot_scripts/legacy_oct12/`, the predictions in `benchmarks/legacy_oct12/`
(protein ID, SAV, predicted effect value, tree STD).

### Setup
1. Install StructMAn at the tag: `git clone https://github.com/kalininalab/StructMAn.git`, `git checkout legacy-oct12-v1`,
   then run `./install.sh` as described in its README.
2. Install StructGuy at the tag: `git clone https://github.com/kalininalab/structguy.git`, `git checkout legacy-oct12-v1`,
   then follow its README. Its README lists the library versions of the runs. The trained model
   `StructGuy_trained_on_goldstandard_strict_v5_2_df_legacy_ot.dump` is attached to the GitHub release of that tag; put it
   into `datasets/Goldstandard/Output/goldstandard_strict_v5_2_df_legacy/` to skip the training.
3. Check out this repository at the tag and unpack the dataset files:
   ```
   git checkout legacy-oct12-v1
   gunzip -k datasets/Goldstandard/goldstandard_strict_v5_2_df.fasta.gz
   gunzip -k datasets/proteingym_substitutions_for_structguy/proteingym_substitutions.fasta.gz
   ```
   Their md5 sums are in `benchmarks/legacy_oct12/input_md5sums.txt`.
4. Download the ProteinGym data the evaluations read, as described in the sections *Predict ProteinGym substitutions* and
   *Predict ProteinGym Clinical Substitutions* below (`prepare_proteingym_for_structguy.py` and
   `prepare_clinvar_for_structguy.py` fill `datasets/ProteinGym/` and
   `datasets/ProteinGym_ClinVar/clinical_ProteinGym_substitutions/`). The ProteinGym zero-shot scores go to
   `benchmarks/zeroshot/` (one `<DMS_id>.csv` per assay) and the supervised ProteinGym scores to
   `benchmarks/supervised/merged_scores_substitutions_DMS.csv`. The supervised benchmark script downloads the ProteinGym
   cross-validation folds itself.
5. All project configurations and run scripts use the conda environment names and the absolute paths of the cluster the release was computed on
   (`/wibicomfs/STBS/alex/StructGuy_evaluation`, conda environments under `/home/agr18/miniconda3`, the StructGuy installs under `/home/agr18/venvs`, scratch folders
   under `/scratch/SCRATCH_NVME`). Replace them with your own paths before running anything, e.g.
   ```
   grep -rl /wibicomfs/STBS/alex/StructGuy_evaluation . | xargs sed -i "s#/wibicomfs/STBS/alex/StructGuy_evaluation#$PWD#g"
   ```

### Pipeline
The steps in order, each with its folder. The `run_*.sh` scripts in these folders are the exact calls of the release runs.
Feature generation runs on CPUs; training, prediction and the supervised benchmark on one GPU.

1. **StructMAn features** (deep mode) of the goldstandard and of ProteinGym substitutions, into
   `datasets/Goldstandard/Output/goldstandard_strict_v5_2_df/` and
   `datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions/`, and of ProteinGym clinical
   substitutions (`datasets/ProteinGym_ClinVar/Output/pg_clinvar_legacy/run_structman_deep.sh`, output in
   `Output/pg_clinvar/`). The StructMAn changelog of the release names the StructMAn states that computed these tables.
2. **Goldstandard features and training**, `datasets/Goldstandard/Output/goldstandard_strict_v5_2_df_legacy/`:
   `run_generate_features.sh`, then `run_build_model.sh` (hyperparameters `configs_and_parameters/hp_for_ptt_xgb.conf`;
   the keys `local_features_N` and `feat_impact_z` are not known to this StructGuy version and are ignored, see
   `hyperparameters.conf` for the values the training used).
3. **ProteinGym features**, `datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy/`:
   `run_generate_features.sh`, then `run_predict.sh`. The prediction writes the processed feature table
   `proteingym_substitutions_legacy_structguy_features_processed.tsv` used in the next step. Its predictions cover the
   187 StructMAn proteins and are not the release result (see step 4).
4. **ProteinGym, one entry per assay**, `datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217/`.
   StructMAn merges input entries with identical sequences, so 54 of the 217 ProteinGym assays share 24 proteins, with the
   mean target value of the group and the function type of one assay. `build_217_assay_table.py` and
   `build_217_assay_multi_savs.py` split them again: every assay gets its own rows, its own measured targets and its own
   function type. `run_predict_and_supervised.sh` then predicts the 217 assays and runs the supervised benchmark (step 6).
   `compare_legacy217_vs_current.py` computes the per-assay Spearman correlations.
5. **ProteinGym clinical substitutions**, `datasets/ProteinGym_ClinVar/Output/pg_clinvar_legacy/`, with two fixes of the
   StructMAn output before the feature generation:
   - `fix_primary_protein_ids.sh`: for 149 proteins StructMAn wrote the ID of another input with the same sequence into
     the `Primary Protein ID` column.
   - GEMME gives all-zero scores for MSA folders with a dot in their name (the RefSeq IDs). `gemme_rerun/prepare_gemme_rerun.py`
     copies the MSAs into dotless folders, `gemme_rerun/run_all.sh` runs GEMME on them (docker image
     `elodielaine/gemme:gemme`) and `gemme_rerun/build_private_msas.py` builds the `msas` folder the configuration points to.

   Then `run_features_and_predict.sh`, and `evaluate_clinvar_legacy.py <predictions>` for the ROC AUCs
   (`clinvar_auc_gemme_fixed.log`).
6. **Supervised benchmark**, `benchmarks/supervised/refit_cv_splits/goldstandard_strict_v5_2_df_legacy_ot/`:
   `supervised_benchmark_legacy_217.py <model.dump> all` (called by `run_predict_and_supervised.sh`) refits the model on
   every fold of the three ProteinGym split schemes and predicts the held-out fold. It caches every fold under
   `<DMS_id>/<scheme>/fold_<k>/` and continues from there when restarted. `supervised_benchmark_legacy.py` is the earlier
   version on the merged table (187 proteins).
7. **Figures**, `plot_scripts/legacy_oct12/`: `make_box_plot.py` (ProteinGym zero-shot, from `model_dms_corr_matrix.tsv`,
   whose StructGuy column is the legacy column of `legacy217_vs_current_per_dms.tsv`), `supervised_benchmark_plots.py`
   (supervised) and `make_clinvar_benchmark_lot.py` (clinical substitutions).

### Known limitations
- Never run two StructGuy jobs on the same machine at the same time: StructMAn's Ray setup calls `ray stop`, which ends
  the Ray jobs of the other run.
- The exact StructMAn calls of the goldstandard and ProteinGym feature tables (step 1) were not recorded; they ran in deep
  mode like `run_structman_deep.sh`.
- The ClinVar AUCs of the newer StructGuy models in `clinvar_auc_gemme_fixed.log` (`goldstandard_strict_ptt`,
  `goldstandard_strict_v5_df_ot`) were predicted with the all-zero GEMME scores and are understated.

## Setup:

### Step 1: Install StructMAn
(estimated time: X, required disk space: X, required memory:)
Follow the instructions in the [StructMAn repository](https://github.com/kalininalab/StructMAn).

### Step 2: Install StructGuy
(estimated time: X, required disk space: 1 Tb, required memory: 800 Gb)
Follow the instructions in the [StructGuy repository](https://github.com/kalininalab/structguy)

### Step 3: Clone the Evaluation repository
 ```
 git clone https://github.com/kalininalab/StructGuy_evaluation.git
 ```
This will create the `StructGuy_evaluation` directory in the current directory.

## Reproduce the MAVE goldstandard (MGS) dataset:

### Step 1: Install MaveTools-Fork

First clone our Fork of the MaveTools Package:
```
git clone https://github.com/AlexanderGress/MaveTools.git
```
This will create a directory called `MaveTools` in the current directory, here call the pip installation while having the StructMAn/StructGuy conda environment active (`conda activate [environment name (i.e. structman)]`):
```
pip install MaveTools/
```

### Step 2: Run the goldstandard dataset generation script

Go into the `StructGuy_evaluation/training_dataset_generation/` directory and call:
```
python make_gold_standard.py
```
(estimated time: X, required disk space: X) \
This script will download the MaveDB and ProteinGym substitutions datasets and stores them into `StructGuy_evaluation/datasets/`. Then it will use those two resources to generate the scaled and filtered goldstandard dataset dedicated for the training of supervised machine learning methods.
>[!NOTE]
>To be further utilized by StructGuy, the dataset needs to be featurized. 

## Generate features for a dataset:

Whether to train on or to predict a dataset, a respective feature table has to be calculated. The first step to do so is the calculation of structural features by applying the [StructMAn](https://github.com/kalininalab/StructMAn) annotation pipeline. Therefor a dataset needs to be prepared to be processable by StructMAn, which is explained in this [tutorial](https://structman.readthedocs.io/en/main/input_formats.html#inputs-dedicated-for-further-procession-with-structguy).
>[!TIP]
>We provide a toy dataset in `StructGuy_evaluation/datasets/Toy_example/toy_example.fasta`. It is in a format ready to be processed by StructMAn. It contains the MAVE data for five proteins, the minimal amount of proteins for the five-fold cross-validation in the hyperparameter optimization.
>
### Calling StructMAn:
```
structman -i [path to dataset] -n [number of threads]
```
* `-i` Path to a StructMAn-readable dataset file.
* `-n` Provides the maximal number of threads that should be used.

>[!TIP]
>For processing the toy example, go to `StructGuy_evaluation/datasets/Toy_example/` and call:
>```
>structman -i toy_example.fasta
>```

StructMAn generates a config file named `[name of dataset].structguy_project.conf` in the corresponding output directory. \
**It is required for the subsequent callings of StructGuy.**
### Calling of non-structural features generation script:
```
structguy generate_features -i [path to structguy_project.conf] -n [number of threads]
```
* `-i` Path to the structuguy_project.conf file that got produced by StructMAn.
* `-n` Provides the maximal number of threads that should be used.

>[!TIP]
>For processing the toy example, go to `StructGuy_evaluation/datasets/Toy_example/` and call:
>```
>structguy generate_features -i Output/toy_example/toy_example.structguy_project.conf
>```

## Train a model:

With and without hyperparameter optimization

### Train StructGuy
>[!TIP]
>Easiest way to use StructGuy is by downloading the model we trained in (add_link_to_publication_later) from [Hugging Face](https://huggingface.co/AGress/StructGuy/blob/main/StructGuy_trained_on_goldstandard.dump)

#### Without Hyperparameter Optimization

```
structguy build_model -i [path to name_of_dataset.structguy_project.conf] --nocv --nohpo --hp [path to a hyperparameter list] -n [number of threads]
```
* `-i` Path to the structuguy_project.conf file that got produced by StructMAn.
* `--nocv` Skips any cross-validation setups and directly trains on the full dataset.
* `--nohpo` Skips the hyperparameter optimization.
* `--hp` Path to a file with a list of hyperparameters. Optional, if not given, default parameters are taken. An example can be found here: `StructGuy_evaluation/configs_and_parameters/structguy_hyperparameters_for_goldstandard.conf`
* `-n` Provides the maximal number of threads that should be used.

>[!TIP]
>For training a model on the toy example with the original set of hyperparameters, go to `StructGuy_evaluation/datasets/Toy_example/` and call:
>```
>structguy build_model -i Output/toy_example/toy_example.structguy_project.conf --nocv --nohpo --hp ../../configs_and_parameters/structguy_hyperparameters_for_goldstandard.conf
>```

#### With Hyperparameter Optimization

>[!WARNING]
>This will consume great amounts of computing resources and time.

```
structguy build_model -i [path to name_of_dataset.structguy_project.conf] --hp [path to a hyperparameter list] -n [number of threads]
```

* `-i` Path to the structuguy_project.conf file that got produced by StructMAn.
* `--hp` Path to a file with a list of hyperparameters that are used as a start for the hyperparameter optimization. Optional, if not given, default parameters are taken. An example can be found here: `StructGuy_evaluation/configs_and_parameters/structguy_hyperparameters_for_goldstandard.conf`
* `-n` Provides the maximal number of threads that should be used.

>[!TIP]
>For optimizing the hyperparameters and training a model on the toy example, go to `StructGuy_evaluation/datasets/Toy_example/` and call:
>```
>structguy build_model -i Output/toy_example/toy_example.structguy_project.conf
>```

## Predict a dataset:

```
structguy predict -i [path to name_of_dataset.structguy_project.conf] -m [path to model.dump file] -n [number of threads]
```

* `-i` Path to the structuguy_project.conf file that got produced by StructMAn.
* `-m` Path to an already trained model, either generated by `structguy build_model` or downloaded from [Hugging Face](https://huggingface.co/AGress/StructGuy/blob/main/StructGuy_trained_on_goldstandard.dump).
* `-n` Provides the maximal number of threads that should be used.

### Predict ProteinGym substitutions

>[!NOTE]
>This section describes the preparations necessary for the "Comparison to unsupervised model from the ProteinGym benchmark" evaluation from the paper.
>This step is computationally expensive and can be omitted, we provide the predictions in `StructGuy_evaluation/benchmarks/proteingym_substitutions_predicted_by_structguy.tsv.gz`

#### Step 1:
Go to the `StructGuy_evaluation/evaluations/` directory and call:

```
python prepare_proteingym_for_structguy.py
```

This downloads the [ProteinGym substitutions](https://proteingym.org/) dataset and generates the StructMAn-readable input file to `StructGuy_evaluation/datasets/proteingym_substitutions_for_structguy/proteingym_substitutions.fasta`

#### Step 2:

Go to the `StructGuy_evaluation/datasets/proteingym_substitutions_for_structguy/` directory and call:

```
structman -i proteingym_substitutions.fasta
```

This will generate an Outfolder directory containing the `StructGuy_evaluation/datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions/proteingym_substitutions.structguy_project.conf` file.

#### Step 3:

Call the StructGuy feature generation pipeline:

```
structguy generate_features -i Output/proteingym_substitutions/proteingym_substitutions.structguy_project.conf
```
Now the dataset is fully featurized is ready for the prediction process of StructGuy.

#### Step 4:

Call the StructGuy prediction pipeline:

```
structguy predict -i Output/proteingym_substitutions/proteingym_substitutions.structguy_project.conf -m [path to model.dump file]
```

### Predict ProteinGym Clinical Substitutions

>[!NOTE]
>This section describes the preparations necessary for the "Application to ProteinGym clinical substitutions" evaluation from the paper.
>This step is computationally expensive and can be omitted, we provide the predictions in `StructGuy_evaluation/benchmarks/proteingym_clinical_substitutions_predicted_by_structguy.tsv.gz`

#### Step 1:
Go to the `StructGuy_evaluation/evaluations/` directory and call:

```
python prepare_clinvar_for_structguy.py
```

This downloads the [ProteinGym clinical substitutions](https://proteingym.org/) dataset and generates the StructMAn-readable input file to `StructGuy_evaluation/datasets/ProteinGym_ClinVar/pg_clinvar.fasta`

#### Step 2:

Go to the  `StructGuy_evaluation/datasets/ProteinGym_ClinVar/` directory and call:

```
structman -i pg_clinvar.fasta
```

This will generate an Outfolder directory containing the `StructGuy_evaluation/datasets/ProteinGym_ClinVar/Output/pg_clinvar/pg_clinvar.structguy_project.conf` file.

#### Step 3:

Call the StructGuy feature generation pipeline:

```
structguy generate_features -i Output/pg_clinvar/pg_clinvar.structguy_project.conf
```
Now the dataset is fully featurized is ready for the prediction process of StructGuy.

#### Step 4:

Call the StructGuy prediction pipeline:

```
structguy predict -i Output/pg_clinvar/pg_clinvar.structguy_project.conf -m [path to model.dump file]
```

## Evaluations

### Generalization vs. Unsupervised ProteinGym Benchmark

>[!NOTE]
>This section corresponds to the "Comparison to unsupervised model from the ProteinGym benchmark" evaluation from the paper.

#### Optional Step 0: Predict ProteinGym Substitutions with StructGuy

Perform the steps explained in the [Prediction section](#Predict-ProteinGym-substitutions)

>[!NOTE]
>If successfully applied, this step generates the `StructGuy_evaluation/datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions/predictions.tsv` file and is used as basis for the evaluation.
>If this file is not present, `StructGuy_evaluation/benchmarks/proteingym_substitutions_predicted_by_structguy.tsv.gz` will be used automatically. 

#### Step 1: Call Evaluation Script

Go to the `StructGuy_evaluation/evaluations/` directory and call:

```
python generalization_vs_unsupervised_benchmark.py
```

This will generate the `generalization_vs_unsupervised.tsv` and `generalization_vs_unsupervised_old_pg.tsv` results tables.

### Evaluation on ProteinGym Clinical Substitutions

>[!NOTE]
>This section corresponds to the "Application to ProteinGym clinical substitutions" evaluation from the paper.

#### Optional Step 0: Predict ProteinGym Clinical Substitutions with StructGuy

Perform the steps explained in the [Prediction section](#Predict-ProteinGym-Clinical-Substitutions)

>[!NOTE]
>If successfully applied, this step generates the `StructGuy_evaluation/datasets/ProteinGym_ClinVar/Output/pg_clinvar/predictions.tsv` file and is used as basis for the evaluation.
>If this file is not present, `StructGuy_evaluation/benchmarks/proteingym_clinical_substitutions_predicted_by_structguy.tsv.gz` will be used automatically. 

#### Step 1: Call Evaluation Script

Go to the `StructGuy_evaluation/evaluations/` directory and call:

```
python evaluate_proteingym_clinvar.py
```

This will print the average protein-wise AUC value for the predictions from StructGuy on the ProteinGym clinical substitutions dataset into the command prompt.

### Evaluation on ProteinGym Supervised Benchmark

>[!NOTE]
>This section corresponds to the "Comparison to supervised models from the ProteinGym benchmark" evaluation from the paper.

Go to the `StructGuy_evaluation/evaluations/` directory and call:

```
python supervised_benchmark.py [overwrite]
```

* When called without `overwrite` the precalculated results from `StructGuy_evaluation/evaluations/supervised_evalution.tsv` are taken.
* When called with `overwrite` the complete supervised benchmark gets repeated and overwrites `StructGuy_evaluation/evaluations/supervised_evalution.tsv` in the process.
>[!WARNING]
>Calling this with overwrite will train and test 3255 individual models and is therefor computationally expensive.

The script will generate the `StructGuy_evaluation/evaluations/supervised_benchmark_mean_rhos.tsv` file that contains the results for the benchmark.
