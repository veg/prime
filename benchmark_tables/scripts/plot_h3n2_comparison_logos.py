import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import logomaker
import os

# Paths
PRIME_PREDS = "data/H3N2/H3N2_prime_predictions.csv"
ESM_PREDS = "data/H3N2/H3N2_esm_predictions.csv"
DMS_PREFS = "data/dms_data/analysis_code/results/H3renumberedprefs/summary_avgprefs.csv"
OUTPUT_FILE = "../verification/h3n2_site_logos.pdf"

# Mapping: H3 site -> (Label, Perth Residue)
SITE_INFO = {
    133: ("Site 133\n(Unconstrained)", "N"),
    145: ("Site 145\n(Antigenic A)", "P"),
    155: ("Site 155\n(Cryptic)", "T"),
    186: ("Site 186\n(PRIME-Only)", "G"),
    226: ("Site 226\n(Receptor)", "I")
}

SITES_H3 = [133, 145, 155, 186, 226]

AMINO_ACIDS = sorted(['A', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L', 'M', 'N', 'P', 'Q', 'R', 'S', 'T', 'V', 'W', 'Y'])

GENETIC_CODE = {
    'ATA':'I', 'ATC':'I', 'ATT':'I', 'ATG':'M', 'ACA':'T', 'ACC':'T', 'ACG':'T', 'ACT':'T',
    'AAC':'N', 'AAT':'N', 'AAA':'K', 'AAG':'K', 'AGC':'S', 'AGT':'S', 'AGA':'R', 'AGG':'R',
    'CTA':'L', 'CTC':'L', 'CTG':'L', 'CTT':'L', 'CCA':'P', 'CCC':'P', 'CCG':'P', 'CCT':'P',
    'CAC':'H', 'CAT':'H', 'CAA':'Q', 'CAG':'Q', 'CGA':'R', 'CGC':'R', 'CGG':'R', 'CGT':'R',
    'GCA':'A', 'GCC':'A', 'GCG':'A', 'GCT':'A', 'GAC':'D', 'GAT':'D', 'GAA':'E', 'GAG':'E',
    'GGA':'G', 'GGC':'G', 'GGG':'G', 'GGT':'G', 'GTA':'V', 'GTC':'V', 'GTG':'V', 'GTT':'V',
    'TAA':'_', 'TAC':'Y', 'TAG':'_', 'TAT':'Y', 'TCA':'S', 'TCC':'S', 'TCG':'S', 'TCT':'S',
    'TTC':'F', 'TTT':'F', 'TTA':'L', 'TTG':'L', 'TGC':'C', 'TGT':'C', 'TGA':'_', 'TGG':'W'
}

def get_aa_probs_from_codons(row):
    aa_probs = {aa: 0.0 for aa in AMINO_ACIDS}
    for codon, aa in GENETIC_CODE.items():
        if aa == '_': continue
        if codon in row:
            aa_probs[aa] += row[codon]
    total = sum(aa_probs.values())
    if total > 0:
        for aa in aa_probs:
            aa_probs[aa] /= total
    return pd.DataFrame([aa_probs])

def get_aa_probs_direct(row):
    aa_probs = {aa: row.get(aa, 0.0) for aa in AMINO_ACIDS}
    total = sum(aa_probs.values())
    if total > 0:
        for aa in aa_probs:
            aa_probs[aa] /= total
    return pd.DataFrame([aa_probs])

def main():
    print("Loading data...")
    prime_df = pd.read_csv(PRIME_PREDS)
    esm_df = pd.read_csv(ESM_PREDS)
    dms_df = pd.read_csv(DMS_PREFS)
    
    # Process DMS map
    dms_map = {}
    for _, row in dms_df.iterrows():
        try:
            s_int = int(row['site'])
            dms_map[s_int] = row
        except (ValueError, TypeError):
            continue
    
    # Setup Figure
    fig, axes = plt.subplots(3, len(SITES_H3), figsize=(16, 8))
    
    for j, h3_site in enumerate(SITES_H3):
        aln_site = h3_site - 1
        label, perth_aa = SITE_INFO[h3_site]
        
        # 1. S-PRIME
        p_row = prime_df[prime_df['site'] == aln_site]
        if not p_row.empty:
            p_probs = get_aa_probs_from_codons(p_row.iloc[0].to_dict())
            logomaker.Logo(p_probs, ax=axes[0, j], color_scheme='skylign_protein')
        
        # 2. DMS
        if h3_site in dms_map:
            d_probs = get_aa_probs_direct(dms_map[h3_site])
            logomaker.Logo(d_probs, ax=axes[1, j], color_scheme='skylign_protein')
            
        # 3. ESM-2
        e_row = esm_df[esm_df['site'] == aln_site]
        if not e_row.empty:
            e_probs = get_aa_probs_direct(e_row.iloc[0].to_dict())
            logomaker.Logo(e_probs, ax=axes[2, j], color_scheme='skylign_protein')
            
        # Titles and Labels
        axes[0, j].set_title(f"{label}\n(Perth: {perth_aa})", fontsize=14, fontweight='bold')
        for i in range(3):
            ax = axes[i, j]
            ax.set_xticks([])
            if j == 0:
                labels = ["S-PRIME", "DMS", "ESM-2"]
                ax.set_ylabel(labels[i], fontsize=14, fontweight='bold')
            else:
                ax.set_ylabel("")
            
            ax.spines['top'].set_visible(False)
            ax.spines['right'].set_visible(False)

    plt.tight_layout()
    plt.savefig(OUTPUT_FILE)
    print(f"Comparison logos saved to {OUTPUT_FILE}")

if __name__ == "__main__":
    main()
