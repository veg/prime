import os
import json
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

# --- Define Crameri Scientific Palettes ---
davos_hex = ["#ebfafa", "#c2e6f2", "#99d1ea", "#70bce2", "#47a7da", "#1e92d2", "#007cc2", "#0065a3", "#004e84", "#003765", "#002046"]
davos_cmap = mcolors.LinearSegmentedColormap.from_list("davos", davos_hex)

vik_hex = ["#002046", "#1e466e", "#416f96", "#6ba0bf", "#9ccde0", "#d1eef3", "#ffffff", "#f9e5d9", "#f3c0ae", "#e69184", "#cf5f5f", "#b12a2a", "#800000"]
vik_cmap = mcolors.LinearSegmentedColormap.from_list("vik", vik_hex)

GENE_ABBR = {
    "adh": "ADH", "adora3": "ADO3", "AMELX": "AMEL", "Bacterial_PTS_trehalose_transporter_suIII": "BPTS",
    "bglobin": "BGLB", "camelid": "CAML", "COL1A1": "COLL", "ENCenv": "ENV", "Fig4E": "FIG4",
    "flavNS5": "FNS5", "HepatitisD": "HEPD", "HIV_RT": "HVRT", "HIVvif": "HVIF",
    "IAV-human-H1N1-HA": "H1N1", "InfluenzaA": "H3N2", "lysin": "LYSN", "lysozyme": "LYSZ",
    "rbcL": "RBCL", "rbp3": "RBP3", "REDIC1": "REDI", "SARS-CoV-2-spike": "SARS",
    "vwf": "VWFF", "yokoyama.rh1.cds.mod.1-990": "YRH1"
}

INFO_SORT = ["LYSZ", "AMEL", "SARS", "HVIF", "FIG4", "BGLB", "LYSN", "HEPD", "ADH", "ENV", "H3N2", "ADO3", "BPTS", "H1N1", "YRH1", "CAML", "REDI", "RBP3", "FNS5", "VWFF", "HVRT", "COLL", "RBCL"]

SCEN_ORDER_ALL = [
    "easy_8", "easy_4", "easy_1", "easy_3", "easy_6", "easy_7", "easy_5", "easy_2",
    "hard_2", "hard_1", "hard_3",
    "diversifying_3", "diversifying_5", "diversifying_8",
    "conserved_5", "conserved_3", "conserved_8", "conserved_10",
    "empirical_mixed_signal", "empirical_conserved_bulk",
    "null_mg94"
]

def main():
    csv_file = '2026-power-sims/power_summary_final.csv'
    if not os.path.exists(csv_file):
        print("CSV summary not found.")
        return
        
    df = pd.read_csv(csv_file)
    df['Gene_Abbr'] = df['Gene'].map(GENE_ABBR)
    
    # 1. Calculate replicate-level FDR
    # FDR = FP / (FP + TP)
    df['FPs'] = df['Null_FPR_Omnibus'] * df['Null_Count']
    df['TPs'] = df['Alt_Power_Omnibus'] * df['Alt_Count']
    df['Total_Disc'] = df['FPs'] + df['TPs']
    
    # Handle zero discoveries: FDR is 0
    df['Replicate_FDR'] = np.where(df['Total_Disc'] > 0, df['FPs'] / df['Total_Disc'], 0)
    
    # 2. Aggregate by (Scenario, Gene)
    stats = df.groupby(['Scenario', 'Gene_Abbr']).agg({
        'Replicate_FDR': 'mean',
        'Alt_Power_Omnibus': 'mean',
        'Replicate': 'count' # Count of replicates
    }).reset_index()
    
    # Mask incomplete combinations (<= 7 reps)
    stats['Is_Complete'] = stats['Replicate'] > 7
    
    # Scenario Averages (over all replicates)
    avg_stats = df.groupby('Scenario').agg({
        'Replicate_FDR': 'mean',
        'Alt_Power_Omnibus': 'mean',
        'Replicate': 'count'
    }).reset_index()
    avg_stats['Gene_Abbr'] = 'AVERAGE'
    avg_stats['Is_Complete'] = True # Averaging over all genes is always "complete"
    
    stats_combined = pd.concat([stats, avg_stats], ignore_index=True)
    y_order = INFO_SORT + ["AVERAGE"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(24, 14))

    def plot_panel(ax, data, values_col, cmap, norm, title, label, scenarios):
        pivot = data.pivot(index="Gene_Abbr", columns="Scenario", values=values_col)
        pivot = pivot.reindex(index=y_order, columns=scenarios)
        
        # Mask for incomplete
        pivot_complete = data.pivot(index="Gene_Abbr", columns="Scenario", values="Is_Complete")
        pivot_complete = pivot_complete.reindex(index=y_order, columns=scenarios).fillna(False)
        
        # Apply mask
        pivot_masked = pivot.copy()
        pivot_masked[~pivot_complete] = np.nan
        
        ax.set_facecolor('#E0E0E0') # Grey for masked/no data
        sns.heatmap(pivot_masked, ax=ax, cmap=cmap, norm=norm, linewidths=0.1, linecolor='white',
                    cbar_kws={'label': label})
        
        ax.set_title(title, fontsize=20)
        ax.set_xlabel("Simulation Scenario", fontsize=16)
        ax.set_ylabel("Dataset (sorted by Info Content)", fontsize=16)
        plt.setp(ax.get_xticklabels(), rotation=45, ha="right", rotation_mode="anchor")
        ax.tick_params(labelsize=12)

    # --- Panel A: Mean Replicate FDR ---
    vmax_fdr = max(0.15, stats_combined['Replicate_FDR'].max())
    norm_fdr = mcolors.TwoSlopeNorm(vmin=0, vcenter=0.10, vmax=vmax_fdr)
    plot_panel(ax1, stats_combined, "Replicate_FDR", vik_cmap, norm_fdr, 
               "A. Mean Replicate FDR (at q ≤ 0.10)", "Mean FDR", SCEN_ORDER_ALL)

    # --- Panel B: Detection Power ---
    SCEN_ORDER_POWER = [s for s in SCEN_ORDER_ALL if s != "null_mg94"]
    plot_panel(ax2, stats_combined, "Alt_Power_Omnibus", davos_cmap, mcolors.Normalize(vmin=0, vmax=1.0), 
               "B. Detection Power (BH corrected, q ≤ 0.10)", "Mean Power", SCEN_ORDER_POWER)

    plt.tight_layout()
    plt.savefig("bench/power_gene_scenarios.png", dpi=300)
    print("Updated scenario-by-gene heatmap (Mean Replicate FDR + Completeness Filter) saved to bench/power_gene_scenarios.png")

if __name__ == "__main__":
    main()
