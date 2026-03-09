import pandas as pd
import numpy as np
import scipy.stats
from Bio.Seq import Seq
import sys

PRIME_PREDS = "bench/H3N2/H3N2_prime_predictions.csv"
DMS_PREFS = "bench/dms_data/analysis_code/results/H3renumberedprefs/summary_avgprefs.csv"
OUTPUT_FILE = "bench/H3N2/prime_dms_comparison.csv"

# Genetic Code
GENETIC_CODE = {
    'ATA':'I', 'ATC':'I', 'ATT':'I', 'ATG':'M',
    'ACA':'T', 'ACC':'T', 'ACG':'T', 'ACT':'T',
    'AAC':'N', 'AAT':'N', 'AAA':'K', 'AAG':'K',
    'AGC':'S', 'AGT':'S', 'AGA':'R', 'AGG':'R',
    'CTA':'L', 'CTC':'L', 'CTG':'L', 'CTT':'L',
    'CCA':'P', 'CCC':'P', 'CCG':'P', 'CCT':'P',
    'CAC':'H', 'CAT':'H', 'CAA':'Q', 'CAG':'Q',
    'CGA':'R', 'CGC':'R', 'CGG':'R', 'CGT':'R',
    'GTA':'V', 'GTC':'V', 'GTG':'V', 'GTT':'V',
    'GCA':'A', 'GCC':'A', 'GCG':'A', 'GCT':'A',
    'GAC':'D', 'GAT':'D', 'GAA':'E', 'GAG':'E',
    'GGA':'G', 'GGC':'G', 'GGG':'G', 'GGT':'G',
    'TCA':'S', 'TCC':'S', 'TCG':'S', 'TCT':'S',
    'TTC':'F', 'TTT':'F', 'TTA':'L', 'TTG':'L',
    'TAC':'Y', 'TAT':'Y', 'TAA':'_', 'TAG':'_',
    'TGC':'C', 'TGT':'C', 'TGA':'_', 'TGG':'W',
}

AMINO_ACIDS = sorted(list(set(GENETIC_CODE.values()) - {'_'}))

def jensen_shannon_divergence(p, q):
    p = np.array(p)
    q = np.array(q)
    # Normalize
    p = p / np.sum(p)
    q = q / np.sum(q)
    m = 0.5 * (p + q)
    return 0.5 * (scipy.stats.entropy(p, m) + scipy.stats.entropy(q, m))

def main():
    print("Loading PRIME predictions...")
    prime_df = pd.read_csv(PRIME_PREDS)
    
    print("Loading DMS preferences...")
    dms_df = pd.read_csv(DMS_PREFS)
    # Clean site column in DMS (remove (HA2) etc if needed, though matching likely on integer part)
    # But wait, earlier we saw sites like "1", "2".
    # We will try to match PRIME site i with DMS site i+1.
    
    # Create a dictionary for fast DMS lookup
    dms_map = {}
    for _, row in dms_df.iterrows():
        s_val = row['site']
        # If site is string like "(HA2)217", we probably don't want it for HA1 comparison.
        # Check if it can be converted to int
        try:
            s_int = int(s_val)
            dms_map[s_int] = row
        except ValueError:
            pass # Ignore HA2 sites for now as we focus on HA1 (0-328)

    results = []
    
    variable_site_count = 0
    
    for _, row in prime_df.iterrows():
        site = int(row['site'])
        is_inv = row['is_invariable']
        
        # We only want VARIABLE sites as per user request
        if is_inv:
            continue
            
        variable_site_count += 1
        
        # Map to DMS site
        dms_site = site + 1
        
        if dms_site not in dms_map:
            # print(f"Warning: DMS data missing for PRIME site {site} (DMS {dms_site})")
            continue
            
        dms_row = dms_map[dms_site]
        
        # 1. Aggregate PRIME codon probs to AA probs
        prime_aa_probs = {aa: 0.0 for aa in AMINO_ACIDS}
        for codon, aa in GENETIC_CODE.items():
            if aa == '_': continue
            if codon in row:
                prime_aa_probs[aa] += row[codon]
        
        # Normalize PRIME probs (just in case)
        total_p = sum(prime_aa_probs.values())
        if total_p > 0:
            for aa in prime_aa_probs:
                prime_aa_probs[aa] /= total_p
        
        # 2. Get DMS probs
        dms_aa_probs = {}
        for aa in AMINO_ACIDS:
            # DMS columns are A, C, D...
            # Check if column exists
            if aa in dms_row:
                dms_aa_probs[aa] = dms_row[aa]
            else:
                dms_aa_probs[aa] = 0.0
        
        # Normalize DMS probs
        total_d = sum(dms_aa_probs.values())
        if total_d > 0:
            for aa in dms_aa_probs:
                dms_aa_probs[aa] /= total_d
        
        # 3. Compare
        p_vec = [prime_aa_probs[aa] for aa in AMINO_ACIDS]
        q_vec = [dms_aa_probs[aa] for aa in AMINO_ACIDS]
        
        # Correlation
        corr, p_val = scipy.stats.pearsonr(p_vec, q_vec)
        spearman, sp_val = scipy.stats.spearmanr(p_vec, q_vec)
        
        # JSD
        jsd = jensen_shannon_divergence(p_vec, q_vec)
        
        results.append({
            'prime_site': site,
            'dms_site': dms_site,
            'pearson_r': corr,
            'pearson_p': p_val,
            'spearman_r': spearman,
            'jsd': jsd
        })

    print(f"Processed {len(results)} variable sites out of {variable_site_count} candidates.")
    
    if len(results) > 0:
        res_df = pd.DataFrame(results)
        print(f"Average Pearson R: {res_df['pearson_r'].mean():.3f}")
        print(f"Average Spearman R: {res_df['spearman_r'].mean():.3f}")
        print(f"Average JSD: {res_df['jsd'].mean():.3f}")
        
        res_df.to_csv(OUTPUT_FILE, index=False)
        print(f"Detailed results saved to {OUTPUT_FILE}")
    else:
        print("No results generated.")

if __name__ == "__main__":
    main()
