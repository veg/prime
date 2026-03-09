# Benchmark Tables & Structural Analysis

This module contains the scripts and data required to regenerate the technical tables and structural analyses for the 24 benchmark datasets.

## Assets Regenerated
- **TAB 5 & 6**: Physicochemical selective fingerprints ($\lambda$ weights and E-PRIME mixture components).
- **TAB 7**: Model comparison between E-PRIME and BUSTED.
- **FIG 5**: Selective fingerprint heatmap across the benchmark.
- **FIG 8**: Side-by-side logos for H3N2 Hemagglutinin (S-PRIME vs. DMS vs. ESM-2).
- **Structural Stats**: Mann-Whitney U tests for RSA-gradient effects.

## Database Schemas

### 1. `data/model_fits.db`
Contains global and site-level model fit statistics for baseline and PRIME models.
- **`fits` table**: `dataset`, `method`, `log_likelihood`, `aic_c`, `test_results` (JSON).

### 2. `data/bs_prime_results.db`
Contains results specifically for the episodic E-PRIME (branch-site) model.
- **`results` table**: `dataset`, `model`, `lambdas` (JSON), `weights` (JSON).

### 3. `data/results.db`
Primary metadata and site-level classifications.
- **`summary` table**: `dataset_name`, `num_sequences`, `num_sites`, `total_tree_length`.
- **`site_results` table**: `dataset_name`, `method`, `site`, `data` (JSON).

## Execution Guide

Run the following commands from this directory:

### 1. Generate Property Weight Tables (TAB 5 & 6)
```bash
python3 scripts/generate_table6.py
```
*This script parses the episodic and global fits to generate the technical parameter tables.*

### 2. Generate Benchmark Heatmap (FIG 5)
```bash
python3 scripts/plot_benchmark_heatmap.py
```
*Creates the vik-scaled heatmap of property importance weights across all benchmark datasets. Output: `verification/benchmark_heatmap.pdf`.*

### 3. Structural Anatomy Analysis (FIG 4)
```bash
python3 scripts/plot_structural_anatomy_boxplot.py
```
*Maps selective constraints to Relative Solvent Accessibility (RSA) and generates the boxplot comparison.*

### 4. Deep Mutational Scanning Validation (FIG 8)
```bash
python3 scripts/plot_h3n2_comparison_logos.py
```
*Generates the side-by-side comparison logos for the five focal sites in H3N2 HA.*

### 5. Comparative Performance Benchmarks (PRIME vs PLMs)
```bash
python3 scripts/compare_methods_dms.py
```
*Calculates Pearson and Spearman correlations between evolutionary predictions and experimental fitness.*

## Methodology Notes
- **Structural Mapping**: Consensus residues are mapped to monomeric PDB chains using Smith-Waterman local alignment.
- **DMS Prefs**: Imputed amino acid preferences from S-PRIME are compared to experimental preferences using Jensen-Shannon Divergence.
