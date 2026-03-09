import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np
import sqlite3
from scipy.stats import kruskal, mannwhitneyu

# Load data from DB
conn = sqlite3.connect("data/site_level_results.db")

# Read tables separately to handle name mismatch
p_df = pd.read_sql_query("SELECT dataset, site, lambda_hydro, lambda_vol, lambda_pol, lambda_helix, lambda_sheet FROM prime_sites_strict", conn)
s_df = pd.read_sql_query("SELECT dataset, site, rsa, rsa_class FROM structure", conn)
conn.close()

# Fix name in Prime DF
p_df['dataset'] = p_df['dataset'].replace({'Mam. beta-globin': 'Mam. \u03b2-globin'})

# Merge
df = pd.merge(p_df, s_df, on=['dataset', 'site'], how='inner')

# Rename for plotting
df = df.rename(columns={
    'lambda_hydro': 'Lambda_Hydrophobicity',
    'lambda_vol': 'Lambda_Volume',
    'lambda_pol': 'Lambda_Isoelectric',
    'lambda_helix': 'Lambda_AlphaHelix',
    'lambda_sheet': 'Lambda_BetaSheet',
    'rsa_class': 'RSA_Bin',
    'rsa': 'RSA',
    'dataset': 'Dataset',
    'site': 'Site'
})

# Filter out invalid RSA
df['RSA'] = df['RSA'].clip(upper=1.0)

# Re-Bin RSA to ensure consistency
df['RSA_Bin'] = pd.cut(df['RSA'], bins=[-0.1, 0.05, 0.25, 1.1], labels=['Buried', 'Intermediate', 'Exposed'])

# Properties
properties = ["Lambda_AlphaHelix", "Lambda_BetaSheet", "Lambda_Hydrophobicity", "Lambda_Isoelectric", "Lambda_Volume"]
prop_labels = {
    "Lambda_AlphaHelix": "Alpha Helix",
    "Lambda_BetaSheet": "Beta Sheet",
    "Lambda_Hydrophobicity": "Hydrophobicity",
    "Lambda_Isoelectric": "Isoelectric Pt",
    "Lambda_Volume": "Volume"
}

# Melt
df_long = pd.melt(df, id_vars=['Dataset', 'Site', 'RSA_Bin'], value_vars=properties, var_name='Property', value_name='Lambda')
df_long['Property'] = df_long['Property'].map(prop_labels)

# Save original for stats
df_stats = df_long.copy()

# Clamp for visualization
df_long['Lambda'] = df_long['Lambda'].clip(-5, 5)

# Plotting
sns.set_style("whitegrid")
sns.set_context("paper", font_scale=1.4)

# Order
order = ['Buried', 'Intermediate', 'Exposed']
unique_props = list(prop_labels.values())

# Custom Palette (Colorblind friendly or distinct)
# Buried (Core): Deep Blue
# Intermediate: Purple/Grey
# Exposed (Surface): Red/Orange
custom_palette = {"Buried": "#377eb8", "Intermediate": "#984ea3", "Exposed": "#e41a1c"}

fig, axes = plt.subplots(1, 5, figsize=(20, 6), sharey=True)

kw_results = {}
pairwise_results = {}

def get_sig_text(p):
    if p < 0.001: return "***"
    elif p < 0.01: return "**"
    elif p < 0.05: return "*"
    return "ns"

for i, prop in enumerate(unique_props):
    ax = axes[i]
    data_viz = df_long[df_long['Property'] == prop]
    data_stats = df_stats[df_stats['Property'] == prop]
    
    # Boxplot with Palette
    sns.boxplot(
        x="RSA_Bin", y="Lambda", hue="RSA_Bin", data=data_viz, order=order, 
        ax=ax, showfliers=False, width=0.6, 
        palette=custom_palette,
        linewidth=1.2,
        legend=False,
        notch=True
    )
    
    ax.set_title(prop, fontweight='bold')
    ax.set_xlabel("")
    if i == 0:
        ax.set_ylabel("Constraint (\u03BB)")
    else:
        ax.set_ylabel("")
        
    ax.axhline(0, color='gray', linestyle='--', linewidth=1)
    
    # --- Statistics ---
    buried = data_stats[data_stats['RSA_Bin'] == 'Buried']['Lambda']
    interm = data_stats[data_stats['RSA_Bin'] == 'Intermediate']['Lambda']
    exposed = data_stats[data_stats['RSA_Bin'] == 'Exposed']['Lambda']
    
    # 1. Kruskal-Wallis
    kw_stat, kw_p = kruskal(buried, interm, exposed)
    kw_results[prop] = kw_p
    
    # 2. Pairwise Post-hoc (MWU + Bonferroni x3)
    pairs = [('Buried', 'Intermediate', buried, interm), 
             ('Intermediate', 'Exposed', interm, exposed)]
    
    # Y-coordinates for brackets
    y_max = data_viz['Lambda'].max() # Use clamped max for placement
    # Ideally use quantile to avoid outlier drift, but here we clamped.
    # Actually boxplot whiskers end at roughly Q3 + 1.5IQR. 
    # Let's place brackets at fixed heights relative to 5 (the clamp limit)
    y_line_1 = 5.5
    y_line_2 = 6.5
    
    # Draw KW result at top
    ax.text(0.5, 1.05, f"KW: {get_sig_text(kw_p)}", transform=ax.transAxes, ha='center', fontsize=10, color='red')

    if kw_p < 0.05:
        # Pairwise
        # B vs I
        s, p_bi = mannwhitneyu(buried, interm, alternative='two-sided')
        p_bi *= 3 # Bonferroni
        
        # I vs E
        s, p_ie = mannwhitneyu(interm, exposed, alternative='two-sided')
        p_ie *= 3
        
        # Store
        pairwise_results[prop] = (p_bi, p_ie)
        
        # Draw B-I Bracket
        if p_bi < 0.05:
            x1, x2 = 0, 1
            ax.plot([x1, x1, x2, x2], [y_line_1, y_line_1+0.2, y_line_1+0.2, y_line_1], lw=1, c='k')
            ax.text((x1+x2)*.5, y_line_1+0.3, get_sig_text(p_bi), ha='center', va='bottom', fontsize=9)
            
        # Draw I-E Bracket
        if p_ie < 0.05:
            x1, x2 = 1, 2
            # Shift up slightly to avoid overlap if both present?
            # Or use same level if non-overlapping x
            # They share x=1. Let's offset y.
            y_h = y_line_2 if p_bi < 0.05 else y_line_1
            
            ax.plot([x1, x1, x2, x2], [y_h, y_h+0.2, y_h+0.2, y_h], lw=1, c='k')
            ax.text((x1+x2)*.5, y_h+0.3, get_sig_text(p_ie), ha='center', va='bottom', fontsize=9)

plt.ylim(-6, 8) # Extended for brackets
plt.tight_layout()
plt.savefig("../verification/structural_anatomy_boxplot.pdf")

print("\n--- Kruskal-Wallis Results ---")
for p, v in kw_results.items():
    print(f"{p}: {v:.2e}")

print("\n--- Pairwise Results (Bonferroni x3) ---")
for p, (bi, ie) in pairwise_results.items():
    print(f"{p}: B-I={bi:.2e}, I-E={ie:.2e}")
