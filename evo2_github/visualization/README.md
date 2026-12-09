# Evo2 plotting scripts (Kodiak)

This is a **first-pass plotting pipeline**. It reads your actual MPRA and Evo2 score files and never fabricates missing values. It does not modify the existing `plots/snv/exploratory` or `plots/snv/metrics` folders.

## Run

```bash
cd /data/upadhyayullava/evo2
module load python/3.12.8
source evo2_env/bin/activate
python evo2_results/plotting_scripts/plot_pipeline.py --mode deletion
python evo2_results/plotting_scripts/plot_pipeline.py --mode evo2-combined
python evo2_results/plotting_scripts/plot_pipeline.py --mode all-models
```

Or run all stages:

```bash
python evo2_results/plotting_scripts/plot_pipeline.py --mode all
```

The program checks the live deletion checkpoint at `results/evo2_deletions_8bp_checkpoint.csv` first, then the archived checkpoint under `evo2_results/deletions`. Wait until the job has completed and its checkpoint has stopped changing before using final figures.

## Output directories

- `evo2_results/plots/deletions/exploratory/`: score histogram, group boxplots, MPRA scatter, group coverage
- `evo2_results/plots/deletions/metrics/`: group ROC, Kendall tau, mean absolute score, TE/non-TE ROC, gene ROC, summary CSV
- `evo2_results/plots/combined_evo2/`: side-by-side and overlaid SNV/deletion ROC, AUC and Kendall tau comparison, summary CSV
- `evo2_results/plots/all_models/`: separate SNV/deletion comparisons for all configured models and overall ROC panels

## Adding all models

The pipeline cannot assume the scale/direction of scores from other predictors. Supply **real column names** found in the master TSV, e.g.:

```bash
python evo2_results/plotting_scripts/plot_pipeline.py --mode all-models \
  --models 'CADD:CADD_raw_score,AVI:AVI_SCORE'
```

Those are examples of available column mappings, **not a claim that they are comparable without transformation**. To compare AlphaGenome, Borzoi, Enformer, etc., first confirm which actual prediction columns or score files exist, whether high score means stronger predicted effect, and whether to take absolute value. The code currently uses the supplied non-Evo2 columns **as-is**, without assuming direction. Model AUCs may be misleading if scores need transformation.

## Important data considerations

- ROC uses `P-Value < 1e-5` for significance and absolute Evo2 score as predictor. One-class groups have undefined ROC/AUC and print `ROC N/A`.
- Kendall tau compares absolute score to absolute MPRA `Value`.
- Baseline is all rows of the relevant variant type; other groups use `conservation_level`.
- A row in the MPRA file is an observation, not necessarily a unique variant.
- SNV and deletion scores use different scoring windows. Compare **AUC and tau**, not raw mean scores across variant types.
- Deletion checkpoint matching uses exact `Chromosome,Position,Ref,Alt` or exact `Variant_ID`. If your deletion data use a different coordinate representation or the master lacks `Variant_ID`, stop and inspect the data rather than forcing an incorrect join.
- If your deletion master represents deletions differently from the built-in one-base deletion heuristic, inspect `variant_type` classification and adjust it to your actual file before running.
- Figures are exploratory and should be inspected before publication; no inferential uncertainty intervals or multiple-testing corrections are included.

## Build one combined TSV (all available model columns)

```bash
python evo2_results/plotting_scripts/build_combined_model_tsv.py
```

Output: `evo2_results/combined_model_scores.tsv`. Contains each MPRA SNV/deletion observation (not one row per unique variant), all original master TSV columns including available AlphaGenome/CADD/AVI/etc., plus Evo2 SNV and deletion signed and absolute scores, MPRA absolute effect, and significance. Missing model predictions remain blank. It does **not** claim every model has a score for every variant. Inspect reported match counts, especially deletion coverage. Extra model files not in the master must be merged separately after confirming keys and score semantics.
