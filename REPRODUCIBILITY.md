# PRIME Reproducibility Package

This package contains verified scripts and data to regenerate primary results from "Characterizing Physicochemical Selection in Protein Evolution with Property-Informed Models (PRIME)".

## Verified Outputs (in `verification/`)
- `genome_wide_summary.pdf` (FIG 1)
- `power_heatmap_6panel.png` (FIG 6)
- `structural_anatomy_boxplot.pdf` (recovered)
- `h3n2_site_logos.pdf` (recovered)
- `method_comparison_stats.txt` (recovered - PRIME vs ESM-2)
- `table5.tex` (TAB 5)

## How to Run
Each subdirectory has its own `README.md` with specific execution instructions. Generally:
1. Navigate to the module directory (e.g., `mammalian_analysis/`).
2. Run the command listed in its README.

## Structure
- `mammalian_analysis/`: Proteome-wide constraints.
- `simulation_study/`: Performance metrics.
- `benchmark_tables/`: Technical comparisons.
- `verification/`: Regenerated assets for comparison with `paper/`.
