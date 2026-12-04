# StructGuy Evaluation Repository

## Legacy release `legacy-oct12-v1`

The joined release `legacy-oct12-v1` has the StructGuy model with the code state of 12 October 2026, plus the
structural-alignment MSA features and the bug fixes in the StructGuy changelog of the release, trained on the goldstandard
`goldstandard_strict_v5_2_df`. It also has the model's benchmarks: ProteinGym zero-shot, ProteinGym supervised (refit on
the random, modulo and contiguous splits) and ProteinGym clinical substitutions. The same tag marks the matching commits in
the three repositories:

| Repository | Tag | Content |
|---|---|---|
| [StructMAn](https://github.com/kalininalab/StructMAn) | `legacy-oct12-v1` | StructMAn 3.0.0 (also tagged `3.0.0`) |
| [structguy](https://github.com/kalininalab/structguy) | `legacy-oct12-v1` | StructGuy 1.1.0 (branch `legacy_oct12`) |
| [StructGuy_evaluation](https://github.com/kalininalab/StructGuy_evaluation) | `legacy-oct12-v1` | This branch (`legacy-oct12`) |

### Results

| Benchmark | StructGuy legacy-oct12-v1 |
|---|---|
| ProteinGym zero-shot, mean Spearman over 217 assays | 0.5356 (median 0.5495; mean of the function-type means 0.5107) |
| ProteinGym supervised refit, mean Spearman over 217 assays | 0.6180 (random 0.6970, modulo 0.5896, contiguous 0.5673; mean of the function-type means 0.6010) |
| Without refit, on the same folds | 0.5307 (mean of the function-type means 0.5148) |
| ProteinGym clinical substitutions, mean protein-wise ROC AUC (2,525 proteins) | 0.9066 (pooled 0.9239) |

Supervised benchmark: for every assay and split scheme, the model is refit on four folds and predicts the fifth. The
predictions of the five test folds are pooled into one Spearman correlation per assay and scheme, and an assay's result
is the mean over the three schemes. Two small assays (F7YBW8_MESOW_Aakre_2015, SPG1_STRSG_Wu_2016) have only four folds
per scheme in the ProteinGym fold files. The supervised benchmark scores the variants of the ProteinGym fold files, so
its results without refit differ from the zero-shot ones. Mean Spearman per ProteinGym function type:

| Function type | Assays | Zero-shot | Without refit | Refit |
|---|---|---|---|---|
| Activity | 43 | 0.513 | 0.515 | 0.586 |
| Binding | 13 | 0.417 | 0.470 | 0.557 |
| Expression | 18 | 0.493 | 0.484 | 0.574 |
| OrganismalFitness | 77 | 0.479 | 0.475 | 0.574 |
| Stability | 66 | 0.651 | 0.631 | 0.714 |

Per-assay values: `datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217/legacy217_vs_current_per_dms.tsv`
(zero-shot, next to the newer StructGuy models and the ProteinGym zero-shot models) and
`benchmarks/supervised/refit_cv_splits/goldstandard_strict_v5_2_df_legacy_ot/supervised_refit_benchmark_summary_20261202_165127.tsv`
(supervised). The figures are in `plot_scripts/legacy_oct12/`, the predictions in `benchmarks/legacy_oct12/`
(protein ID, SAV, predicted effect value, tree STD). `Tree STD` is the standard deviation of a variant's SHAP
contributions over the features, averaged over the four boosters of the model; multi-SAV rows have none. The ProteinGym
table was rebuilt with the fix after StructGuy 1.1.0 (structguy db27e71): 1.1.0 put the `Tree STD` of the 92,267
single SAVs that were only measured as part of multi SAVs into the column as well, which shifted the values of all
following rows, and the column `Error-STD-Correlation` of `protein_wise_results.tsv` in
`datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217/` with them. The predicted
values were not affected and did not change.

#### Zero-shot ProteinGym benchmark per function type
Mean Spearman per ProteinGym function type (number of assays in brackets) over the 217 assays, for StructGuy and the
ProteinGym zero-shot models, with the same evaluation for every model. Sorted by the mean over all assays.

| Model | Activity (43) | Binding (13) | Expression (18) | OrganismalFitness (77) | Stability (66) | Mean of function-type means | Mean |
|---|---|---|---|---|---|---|---|
| VenusREM | 0.504 | 0.456 | 0.533 | 0.469 | 0.650 | 0.5225 | 0.5357 |
| **StructGuy** | **0.513** | **0.417** | **0.493** | **0.479** | **0.651** | **0.5107** | **0.5356** |
| ProSST | 0.457 | 0.478 | 0.507 | 0.431 | 0.652 | 0.5048 | 0.5123 |
| ESCOTT | 0.503 | 0.379 | 0.469 | 0.473 | 0.557 | 0.4761 | 0.4985 |
| PoET | 0.501 | 0.384 | 0.466 | 0.482 | 0.519 | 0.4704 | 0.4898 |
| VespaG | 0.498 | 0.363 | 0.456 | 0.455 | 0.533 | 0.4609 | 0.4817 |
| TranceptEVE-L | 0.492 | 0.359 | 0.457 | 0.466 | 0.500 | 0.4550 | 0.4745 |
| GEMME | 0.485 | 0.368 | 0.438 | 0.456 | 0.519 | 0.4533 | 0.4743 |
| SaProt | 0.466 | 0.371 | 0.488 | 0.388 | 0.592 | 0.4610 | 0.4728 |
| EVE | 0.464 | 0.354 | 0.404 | 0.449 | 0.487 | 0.4317 | 0.4542 |
| ESM1b | 0.436 | 0.281 | 0.406 | 0.368 | 0.500 | 0.3983 | 0.4196 |

Table: `zero_shot_function_types.tsv` in `datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217/`,
written by `zero_shot_function_types.py` from `legacy217_vs_current_per_dms.tsv`.

#### Ablation study and LASSO baseline
Mean Spearman over the 217 ProteinGym assays (zero-shot). The models are trained on `goldstandard_strict_v5_2_df` with the
same calls as the release model: XGBoost with `--ablation` (no structural features), `--no_evo` (no evolutionary
features) or `--no_interaction` (no interaction features), and LASSO (`structguy build_lasso`) with all features,
`--ablation`, `--no_evo` or `--no_interaction`, each with the DataSAIL split of the release and with `--random_split`.

| Model | Split | All features | No structural | No evolutionary | No interaction |
|---|---|---|---|---|---|
| XGBoost | DataSAIL | 0.5356 (release model) | 0.5089 | 0.5109 | 0.5346 |
| LASSO | DataSAIL | 0.5016 | 0.4846 | 0.4782 | 0.5076 |
| LASSO | Random | 0.4843 | 0.4871 | 0.4656 | 0.5035 |

"No structural" drops the structural-alignment MSA features as well: they count as structural features, although
they come from PSIC and GEMME. "No evolutionary" keeps them. Assay by assay, the release model is better than every
other model (Wilcoxon p at most 5e-8): than XGBoost without structural features on 143 of the 217 assays, than XGBoost
without evolutionary features on 165 and than LASSO with all features on 171. "No interaction" drops the feature
groups `PPI contacts` (contacts to other protein chains and homomers) and `non-PPI contacts` (contacts to ligands,
ions, metals, sugars, DNA, RNA and peptides): 534 of the feature table's columns, 134 of the 290 features the release
model kept after its feature filter. The model without them keeps 157 features, and its result hardly differs:
mean Spearman 0.5346 against 0.5356 (median 0.5457 against 0.5495). The release model is better on 115 of the 217
assays (Wilcoxon p = 0.23, mean difference 0.0011). On these assays, the interaction features add nothing measurable
to the zero-shot prediction. The LASSO models even gain from leaving them out: 0.5076 against 0.5016 (DataSAIL split,
better on 142 of the 217 assays, Wilcoxon p = 5e-8) and 0.5035 against 0.4843 (random split, better on 158, p = 2e-11).
Their many sparse contact counts seem to cost a linear model more than they add. All three models were checked to
contain no interaction feature: the 534 columns are empty in their processed training tables, no booster of the
XGBoost model splits on one, and no LASSO coefficient of one is nonzero. In the release model, the interaction
features make 7 to 17 % of the splits but only 2 to 7 % of the total gain per booster (XGBoost `total_gain`); the
feature importance pies show the mean gain per split summed over the features (`gain` of the first booster), where
they reach 32 %. `--no_interaction` is in the StructGuy branch `legacy_oct12` after release 1.1.0
(structguy 113f2d1). Per assay: `ablation_per_dms.tsv` in
`datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217_ablation/`; `ablation_summary.tsv`
next to it has the mean and median of every model, and `compare_ablation.py` prints the per-assay comparisons with the
release model and of every ablated model with the model of the same method and split with all features.

#### Leakage of the earlier goldstandard
`goldstandard_strict_v5_df`, the goldstandard of the earlier StructGuy models, contained entries similar to ProteinGym
assays. `goldstandard_strict_v5_2_df` drops every entry whose best ProteinGym hit has at least 35 % sequence identity
(`datasets/Goldstandard/goldstandard_strict_v5_2_df_removed.tsv`, 222 entries). Mean Spearman of the XGBoost model
trained on `goldstandard_strict_v5_df` (October 2026) against the release model; an assay counts as leaked if its best
hit in `goldstandard_strict_v5_df` has at least 35 % identity
(`datasets/Goldstandard/goldstandard_strict_v5_df_vs_proteingym_substitutions_proteingym_substitutions_best_hits.tsv`):

| Assays | N | v5_df model | Release model | Mean difference | Release model better |
|---|---|---|---|---|---|
| Leaked (identity >= 0.35) | 59 | 0.6302 | 0.6171 | -0.0131 | 20/59 |
| Not leaked | 158 | 0.5043 | 0.5052 | +0.0009 | 74/158 |
| All | 217 | 0.5386 | 0.5356 | -0.0029 | 94/217 |

The two models differ in more than the removed entries: `goldstandard_strict_v5_2_df` is a newer goldstandard version
(112 entries of `goldstandard_strict_v5_df` are gone, 76 are new, 860,574 instead of 557,159 variants), and the feature
tables and the code differ. The not-leaked assays are the control for these differences: on them the two models are
equal (Wilcoxon p = 0.63). The leaked assays lose 0.014 more than the not-leaked ones (Mann-Whitney p = 0.026), most
of it on the 42 assays with a hit of at least 95 % identity (-0.020). Per assay: `leakage_v5_vs_legacy_per_dms.tsv` in
`datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217/`.

### Hardware
Feature generation runs on CPUs. `structguy build_model`, `structguy predict` and the supervised benchmark need an
NVIDIA GPU with CUDA 12 drivers: StructGuy loads cupy and RMM at start and trains and predicts with XGBoost on the GPU
(`--gpu 1`). The release runs used one Tesla V100 with 16 GB; the training needs about 11 GB of GPU memory.

### Data on Zenodo
The trained model, its hyperparameters and the processed feature tables of all three datasets are on Zenodo:
[10.5281/zenodo.24501886](https://doi.org/10.5281/zenodo.24501886). With them the training and all predictions and benchmarks can be rerun
without StructMAn and without the feature generation.

| File | Content |
|---|---|
| `StructGuy_trained_on_goldstandard_strict_v5_2_df_legacy_ot.dump` | The trained model |
| `hp_legacy_oct12.conf` | Hyperparameters of the training (also `configs_and_parameters/hp_legacy_oct12.conf`) |
| `goldstandard_strict_v5_2_df_legacy_structguy_features_processed.dump` | Training set, the exact input of the training run |
| `goldstandard_strict_v5_2_df_legacy_structguy_features_processed.tsv.gz` | Training set as a table |
| `goldstandard_strict_v5_2_df_deep.protein_sequences.fasta` | Sequences of the training set |
| `proteingym_substitutions_legacy_217_structguy_features_processed.tsv.gz` | ProteinGym substitutions, 217 assays |
| `proteingym_substitutions_legacy_217.multi_savs.tsv.gz`, `proteingym_substitutions_legacy_217.protein_sequences.fasta` | Multi-substitution variants and sequences of the 217 assays |
| `pg_clinvar_legacy_structguy_features_processed.tsv.gz` | ProteinGym clinical substitutions |
| `pg_clinvar_protein_sequences_fixed_ids.fasta` | Sequences of the clinical substitutions |
| `md5sums.txt` | md5 sums of the unpacked files |
| `structguy_legacy-oct12-v1_image.tar.zst` | Container image with StructMAn 3.0.0 and StructGuy 1.1.0 installed (see setup step 2) |

### Setup
1. Install StructMAn at the tag: `git clone https://github.com/kalininalab/StructMAn.git`, `git checkout legacy-oct12-v1`,
   then run `./install.sh` as described in its README.
2. Install StructGuy at the tag into the same environment: `git clone https://github.com/kalininalab/structguy.git`,
   `git checkout legacy-oct12-v1`, then `./install.sh -e structman -s <storage folder>` as described in its README.
   Its README lists the library versions of the runs. To only rerun from the Zenodo files, add `-D`: this skips the
   download of UniRef50 and UniRef90 (about 1 TB with the search tables), which only the feature generation needs.
   Instead of steps 1 and 2, the container image of the Zenodo record can be used (StructGuy README, section
   *Container image*); it has no UniRef. Mount the repository and the work folder at the same paths inside, e.g.
   `docker run --rm --gpus all -u $(id -u):$(id -g) -v $PWD:$PWD -v $W:$W -w $PWD localhost/structguy:legacy-oct12-v1 structguy predict ...`.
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
5. The project configurations and run scripts of the release runs (section *Pipeline*) use the conda environment names
   and the absolute paths of the cluster the release was computed on (`/wibicomfs/STBS/alex/StructGuy_evaluation`,
   conda environments under `/home/agr18/miniconda3`, the StructGuy installs under `/home/agr18/venvs`, scratch folders
   under `/scratch/SCRATCH_NVME`). Replace them with your own paths before running them, e.g.
   ```
   grep -rl /wibicomfs/STBS/alex/StructGuy_evaluation . | xargs sed -i "s#/wibicomfs/STBS/alex/StructGuy_evaluation#$PWD#g"
   ```
   The steps of the next section need only the replacement for the supervised benchmark.

### Rerun the training and the predictions from the Zenodo files
Download all files of the Zenodo record into one folder, then, in this repository and in the StructGuy environment:
```
bash benchmarks/legacy_oct12/reenact/setup_reenact.sh <Zenodo folder> <work folder>
W=<work folder>
M=$W/StructGuy_trained_on_goldstandard_strict_v5_2_df_legacy_ot.dump
```
`setup_reenact.sh` unpacks the files into one subfolder per dataset, checks their md5 sums and writes a StructGuy
project configuration into every subfolder (templates in `benchmarks/legacy_oct12/reenact/`). Then:

1. ProteinGym zero-shot (217 assays) and clinical substitutions, both on the GPU:
   ```
   structguy predict -i $W/proteingym_substitutions_legacy_217/proteingym_substitutions_legacy_217.structguy_project.conf -m $M -n 64 --gpu 1
   structguy predict -i $W/pg_clinvar_legacy/pg_clinvar_legacy.structguy_project.conf -m $M -n 64 --gpu 1
   ```
   * `-i` Project configuration of the dataset.
   * `-m` The trained model.
   * `-n` Number of CPU threads.
   * `--gpu 1` Predict on one GPU.

   Each writes `predictions_by_goldstandard_strict_v5_2_df_legacy_ot.tsv` into its subfolder. Compare them with the
   released results (Spearman per assay, protein-wise ROC AUC):
   ```
   python benchmarks/legacy_oct12/reenact/evaluate_reenact.py \
       --proteingym $W/proteingym_substitutions_legacy_217/predictions_by_goldstandard_strict_v5_2_df_legacy_ot.tsv \
       --clinvar $W/pg_clinvar_legacy/predictions_by_goldstandard_strict_v5_2_df_legacy_ot.tsv
   ```
   The evaluation gives the released results: mean Spearman 0.5356 and median 0.5495 over 217 assays (2,465,046
   predicted rows), and a mean protein-wise ROC AUC of 0.9066 (pooled 0.9239, 1,798,909 rows). On one V100, the release
   predictions took 1.7 hours for ProteinGym and 4.7 hours for ClinVar, most of it spent reading the tables. A rerun
   from the Zenodo files on a V100 (3 December 2026) reproduced every predicted value of both tables exactly. The
   column `Tree STD` matches the released one for ClinVar; for ProteinGym it matches only with the STD fix after
   StructGuy 1.1.0 (structguy db27e71), because 1.1.0 shifts it onto the wrong rows when a multi-SAV table is given.
2. Supervised benchmark (GPU): `setup_reenact.sh` links the ProteinGym table into
   `datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217/`, where the benchmark
   reads it. After the path replacement of setup step 5:
   ```
   cd benchmarks/supervised/refit_cv_splits/goldstandard_strict_v5_2_df_legacy_ot
   python supervised_benchmark_legacy_217.py $M all
   ```
   It refits the model on the training folds of all 217 assays and three split schemes (one refit per fold) and
   predicts the held-out folds. The release run took 3.2 days, most of it on two V100s (see *Pipeline*, step 6).
   `python supervised_benchmark_legacy_217.py $M 5` runs the first 5 assays only. The refits read the hyperparameters from
   `configs_and_parameters/structguy_hyperparameters_for_goldstandard.conf`, as in the release run.
3. Training (GPU):
   ```
   structguy build_model -i $W/goldstandard_strict_v5_2_df_legacy/goldstandard_strict_v5_2_df_legacy.structguy_project.conf --nocv --nohpo --gpu 1 --extmem --vram 0.7 --slice_by_slice --hp $W/hp_legacy_oct12.conf -n 64
   ```
   The flags are explained in the StructGuy README. The model is written to `$W/goldstandard_strict_v5_2_df_legacy/`;
   the release training took 49 minutes on a V100, including the parsing of the feature table.
   The training on the GPU is not deterministic: a rerun gives a similar model, not the released one. The feature filter
   after the first round can keep other features, and single assays can differ by several tenths in Spearman. To
   reproduce the published numbers, predict with the released model (step 1).

### Pipeline
The steps of the release runs in order, each with its folder, from the StructMAn runs on. The `run_*.sh` scripts in
these folders are the exact calls. Feature generation runs on CPUs; training, prediction and the supervised benchmark on
one GPU. To start from the processed feature tables instead, see the previous section.

1. **StructMAn features** (deep mode) of the goldstandard and of ProteinGym substitutions, into
   `datasets/Goldstandard/Output/goldstandard_strict_v5_2_df/` and
   `datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions/`, and of ProteinGym clinical
   substitutions (`datasets/ProteinGym_ClinVar/Output/pg_clinvar_legacy/run_structman_deep.sh`, output in
   `Output/pg_clinvar/`). The StructMAn changelog of the release names the StructMAn states that computed these tables.
   All three runs used `--fetch_alignments`: the structure alignments in `alignments_deep/` next to each feature table
   are the input of the structural-alignment MSA features.
2. **Goldstandard features and training**, `datasets/Goldstandard/Output/goldstandard_strict_v5_2_df_legacy/`:
   `run_generate_features.sh`, then `run_build_model.sh` (hyperparameters `configs_and_parameters/hp_for_ptt_xgb.conf`;
   the keys `local_features_N` and `feat_impact_z` are not known to this StructGuy version and are ignored.
   `configs_and_parameters/hp_legacy_oct12.conf` is the same file without them, as the training wrote it to
   `hyperparameters.conf`).
3. **ProteinGym features**, `datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy/`:
   `run_generate_features.sh`, then `run_predict.sh` (with `--overwrite`, so it parses the feature table anew). The
   prediction writes the processed feature table `proteingym_substitutions_legacy_structguy_features_processed.tsv` used
   in the next step. Its predictions cover the
   187 StructMAn proteins and are not the release result (see step 4).
4. **ProteinGym, one entry per assay**, `datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217/`.
   StructMAn merges input entries with identical sequences, so 54 of the 217 ProteinGym assays share 24 proteins, with the
   mean target value of the group and the function type of one assay. `build_217_assay_table.py` and
   `build_217_assay_multi_savs.py` split them again: every assay gets its own rows, its own measured targets and its own
   function type. `compare_legacy217_vs_current.py` computes the per-assay Spearman correlations.
   `zero_shot_function_types.py` turns them into the table per function type.
   `run_production_zero_shot.sh` runs steps 3 and 4 in order: predict, split, predict the 217 assays, compare. The
   release predictions come from `run_production_repredict.sh`, which repeats the prediction of the 217 assays with the
   fix of StructGuy c5a194e on the same processed table. `run_predict_and_supervised.sh` is the call of the first
   release run, which also ran the supervised benchmark.
5. **ProteinGym clinical substitutions**, `datasets/ProteinGym_ClinVar/Output/pg_clinvar_legacy/`, with two fixes of the
   StructMAn output before the feature generation:
   - `fix_primary_protein_ids.sh`: for 149 proteins StructMAn wrote the ID of another input with the same sequence into
     the `Primary Protein ID` column.
   - GEMME gives all-zero scores for MSA folders with a dot in their name (the RefSeq IDs). `gemme_rerun/prepare_gemme_rerun.py`
     copies the MSAs into dotless folders, `gemme_rerun/run_all.sh` runs GEMME on them (docker image
     `elodielaine/gemme:gemme`) and `gemme_rerun/build_private_msas.py` builds the `msas` folder the configuration points to.
     The release StructGuy runs GEMME in dotless folders by itself (StructGuy 28e5c5b); the rerun was needed for the
     StructGuy version of the first run.

   Then `run_generate_features.sh` and `run_predict.sh` (`run_features_and_predict.sh` runs both), and
   `evaluate_clinvar_legacy.py <predictions>` for the ROC AUCs (`clinvar_auc_structural_msa.log`; the first run without
   the structural-alignment MSA features in `clinvar_auc_gemme_fixed.log`). During the feature generation, JET looped
   forever on the structural alignments of three proteins (NP_065069_1, NP_938012_2, NP_002078_1) and blocked the 21
   alignments queued behind them in their containers. `gemme_rescue/run_gemme_rescue.sh` ran these 21 alignments
   (`gemme_rescue/rescue_list.txt`) in their own containers. The three proteins have no structural GEMME features. The
   release StructGuy limits every GEMME run with `gemme_timeout` (StructGuy 57d6a9f). `queue_predict_mickey.sh` is the
   call of the release prediction and evaluation.
6. **Supervised benchmark**, `benchmarks/supervised/refit_cv_splits/goldstandard_strict_v5_2_df_legacy_ot/`:
   `supervised_benchmark_legacy_217.py <model.dump> all` (called by `run_predict_and_supervised.sh`) refits the model on
   every fold of the three ProteinGym split schemes and predicts the held-out fold. It caches every fold under
   `<DMS_id>/<scheme>/fold_<k>/` and continues from there when restarted. With `SUPERVISED_CLAIM=1`, several workers
   share the assays: each claims an assay with an atomic `mkdir` in `claims/` and skips the assays of the others. A
   final run without claim mode reads all cached folds and writes the tables. The release run used
   `run_supervised_claim.sh` with one worker on each of two GPU servers (`run_pipeline_minnie.sh`, which also starts the
   final run, and `queue_mickey_worker.sh`). `supervised_benchmark_legacy.py` is the earlier version on the merged table
   (187 proteins).
7. **Figures**, `plot_scripts/legacy_oct12/`: `make_box_plot.py` (ProteinGym zero-shot, from `model_dms_corr_matrix.tsv`,
   whose StructGuy column is the legacy column of `legacy217_vs_current_per_dms.tsv`), `supervised_benchmark_plots.py`
   (supervised), `make_clinvar_benchmark_lot.py` (clinical substitutions) and `make_feature_important_pies.py`
   (feature importance of the release model, from `goldstandard_strict_v5_2_df_legacy_filtered_features.tsv`, grouped
   with the feature categories of the release StructGuy: the structural-alignment MSA features count as structural
   conservation, as in the ablation study) and `make_both_tasks_scatter.py` (zero-shot Spearman against the ClinVar
   ROC AUC for the models with both; the AUCs of the other models are ProteinGym's clinical leaderboard,
   `proteingym_Summary_performance_clinical_substitutions_AUC.csv`).

8. **Ablation study and LASSO baseline**, `datasets/Goldstandard/Output/goldstandard_strict_v5_2_df_legacy_ablation/`:
   `run_ablation_and_lasso.sh` trains the XGBoost models with `--ablation` and `--no_evo` and the six LASSO models, then
   predicts the 217 assays with all of them. With `--overwrite`, every run parses the unprocessed feature table of the
   release with its filter and writes its own processed tables. The release run moved the three `--random_split` LASSO
   fits to a second machine (`run_lasso_pluto.sh`, `run_lasso_mickey_rest.sh`; `pipeline.log`, `pipeline_pluto.log`).
   `run_lasso_no_interaction.sh` fits the two LASSO models with `--no_interaction` in parallel on two machines and predicts with
   them (`pipeline_lasso_no_interaction_pluto.log`, `pipeline_lasso_no_interaction_mickey.log`).
   `run_no_interaction_mickey.sh` trains and predicts the XGBoost model with `--no_interaction` (StructGuy branch
   `legacy_oct12` at 113f2d1 or later; `pipeline_no_interaction.log`).
   `compare_ablation.py` in `datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions_legacy_217_ablation/`
   computes the table above. The models and their predictions are not part of this repository.
9. **Leakage comparison**: `leakage_v5_vs_legacy.py` in `proteingym_substitutions_legacy_217/`. It needs the
   ProteinGym predictions of the `goldstandard_strict_v5_df` model
   (`datasets/proteingym_substitutions_for_structguy/Output/proteingym_substitutions/predictions_by_goldstandard_strict_v5_df_ot.tsv`),
   which are not part of this repository.

### Known limitations
- Never run two StructGuy jobs on the same machine at the same time: StructMAn's Ray setup calls `ray stop`, which ends
  the Ray jobs of the other run.
- The exact StructMAn calls of the goldstandard and ProteinGym feature tables (step 1) were not recorded; they ran in deep
  mode like `run_structman_deep.sh`.
- The ClinVar AUCs of the newer StructGuy models in `clinvar_auc_gemme_fixed.log` and `clinvar_auc_structural_msa.log`
  (`goldstandard_strict_ptt`, `goldstandard_strict_v5_df_ot`) were predicted with the all-zero GEMME scores and are
  understated.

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
>Easiest way to use StructGuy is to download the trained model of release `legacy-oct12-v1`,
>`StructGuy_trained_on_goldstandard_strict_v5_2_df_legacy_ot.dump`, from [Zenodo](https://doi.org/10.5281/zenodo.24501886).

>[!NOTE]
>`structguy build_model` and `structguy predict` need an NVIDIA GPU (`--gpu 1`), see *Hardware* in the section
>*Legacy release*.

#### Without Hyperparameter Optimization

```
structguy build_model -i [path to name_of_dataset.structguy_project.conf] --nocv --nohpo --hp [path to a hyperparameter list] -n [number of threads] --gpu 1
```
* `-i` Path to the structuguy_project.conf file that got produced by StructMAn.
* `--nocv` Skips any cross-validation setups and directly trains on the full dataset.
* `--nohpo` Skips the hyperparameter optimization.
* `--hp` Path to a file with a list of hyperparameters. Optional, if not given, default parameters are taken. The hyperparameters of the release model are in `StructGuy_evaluation/configs_and_parameters/hp_legacy_oct12.conf`.
* `-n` Provides the maximal number of threads that should be used.
* `--gpu 1` Trains on one GPU.

>[!TIP]
>For training a model on the toy example with the original set of hyperparameters, go to `StructGuy_evaluation/datasets/Toy_example/` and call:
>```
>structguy build_model -i Output/toy_example/toy_example.structguy_project.conf --nocv --nohpo --hp ../../configs_and_parameters/hp_legacy_oct12.conf --gpu 1
>```

#### With Hyperparameter Optimization

>[!WARNING]
>This will consume great amounts of computing resources and time.

```
structguy build_model -i [path to name_of_dataset.structguy_project.conf] --hp [path to a hyperparameter list] -n [number of threads] --gpu 1
```

* `-i` Path to the structuguy_project.conf file that got produced by StructMAn.
* `--hp` Path to a file with a list of hyperparameters that are used as a start for the hyperparameter optimization. Optional, if not given, default parameters are taken. An example can be found here: `StructGuy_evaluation/configs_and_parameters/hp_legacy_oct12.conf`
* `-n` Provides the maximal number of threads that should be used.
* `--gpu 1` Trains on one GPU.

>[!TIP]
>For optimizing the hyperparameters and training a model on the toy example, go to `StructGuy_evaluation/datasets/Toy_example/` and call:
>```
>structguy build_model -i Output/toy_example/toy_example.structguy_project.conf --gpu 1
>```

## Predict a dataset:

```
structguy predict -i [path to name_of_dataset.structguy_project.conf] -m [path to model.dump file] -n [number of threads] --gpu 1
```

* `-i` Path to the structuguy_project.conf file that got produced by StructMAn.
* `-m` Path to an already trained model, either generated by `structguy build_model` or downloaded from [Zenodo](https://doi.org/10.5281/zenodo.24501886) (`StructGuy_trained_on_goldstandard_strict_v5_2_df_legacy_ot.dump`).
* `-n` Provides the maximal number of threads that should be used.
* `--gpu 1` Predicts on one GPU.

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
structguy predict -i Output/proteingym_substitutions/proteingym_substitutions.structguy_project.conf -m [path to model.dump file] --gpu 1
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
structguy predict -i Output/pg_clinvar/pg_clinvar.structguy_project.conf -m [path to model.dump file] --gpu 1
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
