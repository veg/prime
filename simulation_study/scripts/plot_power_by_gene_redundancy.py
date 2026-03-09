import os
import json
import glob
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import re

BASE_DIR = "2026-power-sims"

GENE_ABBR = {
    "adh": "ADH", "adora3": "ADO3", "AMELX": "AMEL", "Bacterial_PTS_trehalose_transporter_suIII": "BPTS",
    "bglobin": "BGLB", "camelid": "CAML", "COL1A1": "COLL", "ENCenv": "ENV", "Fig4E": "FIG4",
    "flavNS5": "FNS5", "HepatitisD": "HEPD", "HIV_RT": "HVRT", "HIVvif": "HVIF",
    "IAV-human-H1N1-HA": "H1N1", "InfluenzaA": "H3N2", "lysin": "LYSN", "lysozyme": "LYSZ",
    "rbcL": "RBCL", "rbp3": "RBP3", "REDIC1": "REDI", "SARS-CoV-2-spike": "SARS",
    "vwf": "VWFF", "yokoyama.rh1.cds.mod.1-990": "YRH1"
}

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

def main():
    files = glob.glob(os.path.join(BASE_DIR, "*/*.PRIME.json"))
    site_records = []

    print(f"Processing {len(files)} files for gene-specific redundancy analysis...")

    for fp in files:
        if "temp" in fp or "smoke_test" in fp or "null_mg94" in fp: continue
        
        # Parse gene
        fname = os.path.basename(fp)
        match = re.match(r"(.+)\.rep(\d+)\.nex\.PRIME\.json", fname)
        if not match: continue
        gene = match.group(1)
        abbr = GENE_ABBR.get(gene, gene)

        try:
            with open(fp, 'r') as f:
                data = json.load(f)
            
            site_data = data["MLE"]["content"]["0"]
            n_sites = len(site_data)
            cut_point = int(n_sites * 0.8)
            
            raw_ps = []
            valid_rows = []
            for i, row in enumerate(site_data):
                if len(row) >= 25:
                    raw_ps.append(row[9])
                    valid_rows.append(i)
            
            if not raw_ps: continue
            is_sig = benjamini_hochberg(raw_ps, alpha=0.10)
            
            for idx_in_valid, site_idx in enumerate(valid_rows):
                if site_idx >= cut_point:
                    row = site_data[site_idx]
                    subs = int(row[5])
                    naa = int(row[6])
                    if subs > 0 and naa > 0:
                        site_records.append({
                            "Gene": abbr,
                            "R": subs / naa,
                            "Detected": int(is_sig[idx_in_valid])
                        })
        except:
            continue

    df = pd.DataFrame(site_records)
    
    # Redundancy Bins
    r_bins = [0, 1, 2, 3, 5, 10, 20, 100]
    r_labels = ['1.0', '2.0', '3.0', '5.0', '10', '20', '>20']
    df['R_bin'] = pd.cut(df['R'], bins=r_bins, labels=r_labels)

    # Aggregate
    summary = df.groupby(['Gene', 'R_bin'], observed=True).agg({'Detected': ['mean', 'count']}).reset_index()
    summary.columns = ['Gene', 'R_bin', 'Power', 'Count']
    summary['R_val'] = summary['R_bin'].astype(str).str.replace('>', '').astype(float)

    # Plotting
    sns.set_style("whitegrid")
    g = sns.FacetGrid(summary, col="Gene", col_wrap=5, height=4, aspect=1.2, sharex=True, sharey=True)
    
    def plot_gene_redundancy(data, **kwargs):
        ax = plt.gca()
        # Scale bubbles by log count for visibility
        sizes = np.log10(data['Count'] + 1) * 50
        ax.scatter(data['R_val'], data['Power'], s=sizes, color='#2c7bb6', alpha=0.4)
        ax.plot(data['R_val'], data['Power'], 'o-', color='#2c7bb6', linewidth=2, markersize=4)
        ax.set_ylim(-0.05, 1.05)
        ax.set_xlim(0, 25)

    g.map_dataframe(plot_gene_redundancy)
    g.set_axis_labels("Redundancy Ratio (R)", "Detection Power (q ≤ 0.10)")
    g.set_titles("{col_name}")
    
    plt.tight_layout()
    plt.savefig("bench/power_by_gene_redundancy.png", dpi=300)
    print("Saved gene-specific redundancy power figure to bench/power_by_gene_redundancy.png")

if __name__ == "__main__":
    main()
