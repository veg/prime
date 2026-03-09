import os
import json
import glob
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import re

# --- Define Crameri Scientific Palettes ---
davos_hex = ["#ebfafa", "#c2e6f2", "#99d1ea", "#70bce2", "#47a7da", "#1e92d2", "#007cc2", "#0065a3", "#004e84", "#003765", "#002046"]
davos_cmap = mcolors.LinearSegmentedColormap.from_list("davos", davos_hex)

vik_hex = ["#002046", "#1e466e", "#416f96", "#6ba0bf", "#9ccde0", "#d1eef3", "#ffffff", "#f9e5d9", "#f3c0ae", "#e69184", "#cf5f5f", "#b12a2a", "#800000"]
vik_cmap = mcolors.LinearSegmentedColormap.from_list("vik", vik_hex)

BASE_DIR = "../../2026-power-sims"

def benjamini_hochberg(p_values, alpha=0.10):
    m = len(p_values)
    if m == 0: return np.array([], dtype=bool)
    p_values = np.array(p_values)
    sorted_indices = np.argsort(p_values)
    sorted_p = p_values[sorted_indices]
    ranks = np.arange(1, m + 1)
    critical_vals = (ranks / m) * alpha
    reject_mask = sorted_p <= critical_vals
    if np.any(reject_mask):
        max_k_idx = np.max(np.where(reject_mask)[0])
        rejected_sorted_indices = sorted_indices[:max_k_idx+1]
        results = np.zeros(m, dtype=bool)
        results[rejected_sorted_indices] = True
        return results
    else:
        return np.zeros(m, dtype=bool)

def get_bin_label(val, bins):
    for i in range(len(bins)-1):
        if bins[i] <= val < bins[i+1]:
            if bins[i+1] - bins[i] == 1:
                return str(bins[i])
            else:
                return f"{bins[i]}-{bins[i+1]-1}"
    return f">{bins[-1]}"

SUBS_BINS = [1, 2, 3, 4, 5, 7, 10, 13, 16, 20, 25, 30, 35, 40, 100]
AA_BINS = [2, 3, 4, 5, 6, 8, 10, 12, 15, 21]

def get_stroke_color(val, cmap, norm):
    if np.isnan(val): return 'black'
    rgba = cmap(norm(val))
    lum = 0.299 * rgba[0] + 0.587 * rgba[1] + 0.114 * rgba[2]
    return 'white' if lum < 0.5 else 'black'

def main():
    files = glob.glob(os.path.join(BASE_DIR, "*/*.PRIME.json"))
    stats_heatmap = {}
    site_records = []

    print(f"Processing {len(files)} files...")

    for fp in files:
        if "temp" in fp or "smoke_test" in fp: continue
        try:
            with open(fp, 'r') as f:
                data = json.load(f)
            site_data = data["MLE"]["content"]["0"]
            n_sites = len(site_data)
            cut_point = int(n_sites * 0.8)
            
            # 1. Collect all p-values for BH
            raw_ps = []
            valid_rows = []
            for i, row in enumerate(site_data):
                if len(row) >= 25:
                    raw_ps.append(row[9])
                    valid_rows.append(i)
            
            if not raw_ps: continue
            is_sig_bh = benjamini_hochberg(raw_ps, alpha=0.10)
            
            # 2. Extract statistics using correct alignment
            for idx_in_valid, site_idx in enumerate(valid_rows):
                row = site_data[site_idx]
                is_alt = (site_idx >= cut_point)
                subs = int(row[5])
                naa = int(row[6])
                
                # Apply informative filters
                if subs > 0 and naa > 1:
                    p_val = row[9]
                    sig_raw = (p_val <= 0.05)
                    sig_bh = is_sig_bh[idx_in_valid]
                    
                    s_label = get_bin_label(subs, SUBS_BINS)
                    a_label = get_bin_label(naa, AA_BINS)
                    key = (s_label, a_label, is_alt)
                    
                    if key not in stats_heatmap:
                        stats_heatmap[key] = {'total': 0, 'raw': 0, 'bh': 0}
                    stats_heatmap[key]['total'] += 1
                    if sig_raw: stats_heatmap[key]['raw'] += 1
                    if sig_bh: stats_heatmap[key]['bh'] += 1
                    
                    site_records.append({"Is_Alt": is_alt, "R": subs / naa, "Sig_Raw": sig_raw, "Sig_BH": sig_bh})
        except:
            continue

    df_heatmap = pd.DataFrame([{**{"Substitutions": k[0], "Unique_AA": k[1], "Is_Alt": k[2]}, 
                                 **{"Rate_Raw": v['raw']/v['total'], "Rate_BH": v['bh']/v['total'], "Total": v['total']}}
                                for k, v in stats_heatmap.items()])
    
    df_sites = pd.DataFrame(site_records)
    r_bins = [0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 7.5, 10, 20, 100]
    r_labels = ['0.5', '1.0', '1.5', '2.0', '2.5', '3.0', '4.0', '5.0', '7.5', '10', '20', '>20']
    df_sites['R_bin'] = pd.cut(df_sites['R'], bins=r_bins, labels=r_labels)

    subs_ordered = [get_bin_label(b, SUBS_BINS) for b in SUBS_BINS[:-1]]
    aa_ordered = [get_bin_label(b, AA_BINS) for b in AA_BINS[:-1]]

    fig, axes = plt.subplots(3, 2, figsize=(22, 26))

    def plot_heatmap_panel(ax, data, values_col, cmap, norm, title, cbar_label, row, col):
        pivot = data.pivot(index="Unique_AA", columns="Substitutions", values=values_col).reindex(index=aa_ordered, columns=subs_ordered)
        pivot_total = data.pivot(index="Unique_AA", columns="Substitutions", values="Total").reindex(index=aa_ordered, columns=subs_ordered)
        ax.set_facecolor('#E0E0E0') 
        sns.heatmap(pivot, ax=ax, cmap=cmap, norm=norm, linewidths=0.1, linecolor='white', cbar_kws={'label': cbar_label, 'shrink': 0.8}, square=True)
        cbar = ax.collections[0].colorbar
        cbar.set_label(cbar_label, fontsize=16)
        cbar.ax.tick_params(labelsize=14)
        max_total = data['Total'].max()
        max_radius = 0.45 
        for y_idx, aa_lab in enumerate(aa_ordered):
            for x_idx, subs_lab in enumerate(subs_ordered):
                val = pivot.loc[aa_lab, subs_lab]
                count = pivot_total.loc[aa_lab, subs_lab]
                if not np.isnan(count) and count > 0:
                    radius = np.sqrt(count / max_total) * max_radius
                    stroke = get_stroke_color(val, cmap, norm)
                    circle = plt.Circle((x_idx + 0.5, y_idx + 0.5), radius, color=stroke, fill=False, linewidth=0.8, alpha=0.6)
                    ax.add_patch(circle)
        ax.invert_yaxis()
        ax.set_title(title, fontsize=20, pad=20)
        if row == 1: ax.set_xlabel("Substitutions (binned)", fontsize=18)
        else: ax.set_xlabel("")
        if col == 0: ax.set_ylabel("Unique Amino Acids (binned)", fontsize=18)
        else: ax.set_ylabel("")
        ax.tick_params(axis='both', which='major', labelsize=14)

    # --- HEATMAPS ---
    df_fp = df_heatmap[df_heatmap['Is_Alt'] == False]
    norm_raw = mcolors.TwoSlopeNorm(vmin=0, vcenter=0.05, vmax=max(0.1, df_fp['Rate_Raw'].max()))
    norm_bh = mcolors.TwoSlopeNorm(vmin=0, vcenter=0.10, vmax=max(0.15, df_fp['Rate_BH'].max()))
    plot_heatmap_panel(axes[0,0], df_fp, "Rate_Raw", vik_cmap, norm_raw, "A. False Positive Rate (Raw, p ≤ 0.05)", "FPR (Center at 0.05)", 0, 0)
    plot_heatmap_panel(axes[0,1], df_fp, "Rate_BH", vik_cmap, norm_bh, "B. False Positive Rate (BH corrected, q ≤ 0.10)", "FPR (Center at 0.10)", 0, 1)

    df_tp = df_heatmap[df_heatmap['Is_Alt'] == True]
    norm_p = mcolors.Normalize(vmin=0, vmax=1.0)
    plot_heatmap_panel(axes[1,0], df_tp, "Rate_Raw", davos_cmap, norm_p, "C. Detection Power (Raw, p ≤ 0.05)", "Power", 1, 0)
    plot_heatmap_panel(axes[1,1], df_tp, "Rate_BH", davos_cmap, norm_p, "D. Detection Power (BH corrected, q ≤ 0.10)", "Power", 1, 1)

    # --- REDUNDANCY PLOTS ---
    def plot_redundancy(ax, data, title, ylabel, is_fpr=False):
        summary = data.groupby('R_bin', observed=False).agg({'Sig_Raw': ['mean', 'count'], 'Sig_BH': 'mean'}).reset_index()
        summary.columns = ['R_bin', 'Rate_Raw', 'Total', 'Rate_BH']
        summary['R_val'] = summary['R_bin'].astype(str).str.replace('>', '').astype(float)
        
        # Bubbles for density
        max_count = summary['Total'].max()
        sizes = (summary['Total'] / max_count) * 1000
        
        ax.scatter(summary['R_val'], summary['Rate_Raw'], s=sizes, color='#d7191c', alpha=0.2, edgecolors='none')
        ax.scatter(summary['R_val'], summary['Rate_BH'], s=sizes, color='#2c7bb6', alpha=0.2, edgecolors='none')
        
        ax.plot(summary['R_val'], summary['Rate_Raw'], 'o-', label='Raw (p ≤ 0.05)', color='#d7191c', linewidth=2, markersize=4)
        ax.plot(summary['R_val'], summary['Rate_BH'], 's-', label='BH (q ≤ 0.10)', color='#2c7bb6', linewidth=2, markersize=4)
        
        if is_fpr:
            ax.axhline(0.05, color='#d7191c', linestyle='--', alpha=0.5, label='Nominal 0.05')
            ax.axhline(0.10, color='#2c7bb6', linestyle='--', alpha=0.5, label='Nominal 0.10')
        else:
            # Logistic Regression overlay for Power panel
            # Coefficients from scripts/analyze_redundancy_logistic.py (manual recompute q)
            intercept = -2.4553
            coef_log_r = 2.2143
            r_range = np.linspace(summary['R_val'].min(), summary['R_val'].max(), 100)
            p_pred = 1 / (1 + np.exp(-(intercept + coef_log_r * np.log(r_range))))
            ax.plot(r_range, p_pred, '--', color='black', alpha=0.8, label='Predicted (Logit)')
        
        ax.set_title(title, fontsize=20, pad=20)
        ax.set_xlabel("Redundancy Ratio (R = Subs / Unique AA)", fontsize=18)
        ax.set_ylabel(ylabel, fontsize=18)
        ax.tick_params(labelsize=14)
        ax.legend(fontsize=14)
        ax.grid(True, linestyle='--', alpha=0.6)

    plot_redundancy(axes[2,0], df_sites[df_sites['Is_Alt'] == False], "E. False Positive Rate vs. Redundancy", "Mean FPR", is_fpr=True)
    plot_redundancy(axes[2,1], df_sites[df_sites['Is_Alt'] == True], "F. Detection Power vs. Redundancy", "Mean Power")

    plt.suptitle("S-PRIME Performance Characterization: Informational Depth vs. Detection Rate", fontsize=28, y=0.99)
    plt.tight_layout(rect=[0, 0.03, 1, 0.97])
    plt.savefig("../verification/power_heatmap_6panel.png", dpi=300)
    print("Saved fixed 6-panel figure to verification/power_heatmap_6panel.png")

if __name__ == "__main__":
    main()
