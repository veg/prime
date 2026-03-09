# Simulation Study (S-PRIME Performance)

This module contains the scripts and data required to regenerate the performance assessment (Power and False Positive Rate) of the site-level S-PRIME implementation.

## Assets Regenerated
- **FIG 6**: `power_heatmap_6panel.png` (Determinants of detection: Subs, $N_{aa}$, Tree Length, and Constraint intensity).
- **FIG 7**: `power_gene_scenarios.png` (Full gene-by-scenario heatmap for Power and FDR).
- **SFIG 2**: `power_by_gene_redundancy.png` (Scaling of power with the redundancy ratio $R$).

## Database Schema (`data/simulation_results.db`)

The outcomes of ~23,000 selective scenarios are stored in the `simulations` table:

| Column | Type | Description |
| :--- | :--- | :--- |
| `file` | TEXT | Identifier for the benchmark gene and selective scenario. |
| `model` | TEXT | selective regime (e.g., `conserved_volume`, `diversifying_pI`). |
| `replicate` | INT | Simulation replicate ID (1-100). |
| `mg94_logl` | REAL | Log-likelihood under the neutral MG94 null. |
| `prime_logl` | REAL | Log-likelihood under the S-PRIME alternative. |
| `prime_lrt` | TEXT | JSON string containing site-level $p$-values for the omnibus test. |

## Execution Guide

Run the following commands from this directory:

### 1. Generate Main Performance Heatmap (FIG 6)
```bash
python3 scripts/plot_power_heatmap.py
```
*This script aggregates site-level $p$-values across all replicates to calculate Power and FDR as a function of informational covariates. Output: `verification/power_heatmap_6panel.png`.*

### 2. Generate Gene-by-Scenario Heatmap (FIG 7)
```bash
python3 scripts/plot_power_gene_scenarios.py
```
*Estimated runtime: ~30 seconds.*

### 3. Analyze Redundancy Ratio Scaling (SFIG 2)
```bash
python3 scripts/analyze_redundancy_logistic.py
```
*This script performs the logistic regression analysis to identify the $R > 2.0$ discovery threshold.*

## Methodology Notes
- **Chimeric Simulations**: selective signals are injected into the final 20% of sites in a neutral alignment.
- **FDR Control**: Performance is assessed after Benjamini-Hochberg correction ($q \le 0.10$).
