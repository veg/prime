# Mammalian Genome-wide Analysis

This module contains the scripts and data required to regenerate the proteome-wide characterization of physicochemical selective pressures across 18,944 mammalian genes.

## Assets Regenerated
- **FIG 1**: `genome_wide_summary.pdf` (Distributions of $\lambda$ importance weights and model fit improvements).
- **FIG 2**: Selective regime pattern counts (Used to generate the "Dominant Selective Regimes" heatmap).
- **FIG 3**: `case_studies.pdf` (Comparison of biophysical constraints in Cadherins vs. Nuclear Receptors and Defensins vs. Ribosomal Proteins).

## Data Schema (`data/genome_wide_summary.csv`)

The primary data source is a comprehensive CSV file containing the following columns for each analyzed gene:

| Column | Description |
| :--- | :--- |
| `Gene` | Standard gene symbol (HGNC). |
| `AIC_MG94` | AICc for the baseline MG94 codon model. |
| `AIC_CORA` | AICc for the CoRa (Conservative vs. Radical) model. |
| `AIC_PRIME` | AICc for the G-PRIME 5-prop model. |
| `Delta_PRIME_MG94` | Improvement in fit for PRIME over MG94 (Positive = better fit). |
| `Lambda_[Property]` | Maximum Likelihood Estimate (MLE) for importance weights ($\lambda$) for Alpha-Helix, Beta-Sheet, Hydrophobicity, Isoelectric Point, and Volume. |

## Execution Guide

Run the following commands from this directory:

### 1. Generate Main Summary (FIG 1)
```bash
Rscript scripts/plot_genome_wide.R
```
*Estimated runtime: ~5 seconds.*

### 2. Dissect Selective Patterns (FIG 2 Stats)
```bash
python3 scripts/analyze_property_patterns.py
```
*This script identifies the frequency of multi-property selective regimes (e.g., sites conserved for volume but diversifying for charge).*

### 3. Generate Comparative Case Studies (FIG 3)
```bash
Rscript scripts/plot_case_studies.R
```
*Estimated runtime: ~10 seconds. Output: `verification/case_studies.pdf`.*

## Statistical Notes
- Synergy between rate heterogeneity and physicochemical heterogeneity is quantified using **Interaction Information ($I$)**.
- Significant property weights are identified using Likelihood Ratio Tests (LRTs) with a False Discovery Rate (FDR) threshold of 0.05.
