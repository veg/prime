import pandas as pd
import numpy as np
import scipy.stats
import sys

PRIME_PREDS = "bench/H3N2/H3N2_prime_predictions.csv"

MEME_PREDS = "bench/H3N2/H3N2_meme_predictions.csv"

ESM_PREDS = "bench/H3N2/H3N2_esm_predictions.csv"

DMS_PREFS = "bench/dms_data/analysis_code/results/H3renumberedprefs/summary_avgprefs.csv"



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



def get_aa_probs(row):

    aa_probs = {aa: 0.0 for aa in AMINO_ACIDS}

    for codon, aa in GENETIC_CODE.items():

        if aa == '_': continue

        if codon in row:

            aa_probs[aa] += row[codon]

    total = sum(aa_probs.values())

    if total > 0:

        for aa in aa_probs:

            aa_probs[aa] /= total

    return [aa_probs[aa] for aa in AMINO_ACIDS]



def get_direct_aa_probs(row):

    # For files that already have AA columns (ESM)

    aa_probs = {}

    for aa in AMINO_ACIDS:

        aa_probs[aa] = row.get(aa, 0.0)

    total = sum(aa_probs.values())

    if total > 0:

        for aa in aa_probs:

            aa_probs[aa] /= total

    return [aa_probs[aa] for aa in AMINO_ACIDS]



def get_dms_probs(row):

    aa_probs = {aa: 0.0 for aa in AMINO_ACIDS}

    for aa in AMINO_ACIDS:

        if aa in row:

            aa_probs[aa] = row[aa]

    total = sum(aa_probs.values())

    if total > 0:

        for aa in aa_probs:

            aa_probs[aa] /= total

    return [aa_probs[aa] for aa in AMINO_ACIDS]



def jsd(p, q):

    p = np.array(p)

    q = np.array(q)

    m = 0.5 * (p + q)

    return 0.5 * (scipy.stats.entropy(p, m) + scipy.stats.entropy(q, m))



def main():

    print("Loading data...")

    prime_df = pd.read_csv(PRIME_PREDS)

    meme_df = pd.read_csv(MEME_PREDS)

    esm_df = pd.read_csv(ESM_PREDS)

    dms_df = pd.read_csv(DMS_PREFS)

    

    dms_map = {}

    for _, row in dms_df.iterrows():

        try:

            s_int = int(row['site'])

            dms_map[s_int] = row

        except ValueError:

            pass



        # Load Significant Sites



        # SIG_SITES_FILE = "bench/H3N2/significant_sites.txt"



        sig_sites = None



        # try:



        #     with open(SIG_SITES_FILE, 'r') as f:



        #         for line in f:



        #             sig_sites.add(int(line.strip()))



        #     print(f"Loaded {len(sig_sites)} significant sites for filtering.")



        # except FileNotFoundError:



        #     print("Significant sites file not found. Running on all variable sites.")



        #     sig_sites = None



    



    results = []

    

    # We compare on variable sites. 

    for i in range(len(prime_df)):

        p_row = prime_df.iloc[i]

        m_row = meme_df.iloc[i]

        e_row = esm_df.iloc[i]

        site = int(p_row['site'])

        

        # Filter for significant sites if loaded

        if sig_sites is not None and site not in sig_sites:

            continue

        

        # Only compare if variable

        if p_row['is_invariable']: continue

        

        dms_site = site + 1

        if dms_site not in dms_map: continue

        

        dms_row = dms_map[dms_site]

        

        p_vec = get_aa_probs(p_row)

        m_vec = get_aa_probs(m_row)

        e_vec = get_direct_aa_probs(e_row)

        d_vec = get_dms_probs(dms_row)

        

        # PRIME vs DMS

        p_corr, _ = scipy.stats.pearsonr(p_vec, d_vec)

        p_spear, _ = scipy.stats.spearmanr(p_vec, d_vec)

        p_jsd = jsd(p_vec, d_vec)

        

        # MEME vs DMS

        m_corr, _ = scipy.stats.pearsonr(m_vec, d_vec)

        m_spear, _ = scipy.stats.spearmanr(m_vec, d_vec)

        m_jsd = jsd(m_vec, d_vec)

        

        # ESM vs DMS
        e_corr, _ = scipy.stats.pearsonr(e_vec, d_vec)
        e_spear, _ = scipy.stats.spearmanr(e_vec, d_vec)
        e_jsd = jsd(e_vec, d_vec)

        # 4. Strongly preferred set analysis (Prob > 0.10)
        d_pref = {aa for i, aa in enumerate(AMINO_ACIDS) if d_vec[i] > 0.10}
        p_pref = {aa for i, aa in enumerate(AMINO_ACIDS) if p_vec[i] > 0.10}
        m_pref = {aa for i, aa in enumerate(AMINO_ACIDS) if m_vec[i] > 0.10}
        e_pref = {aa for i, aa in enumerate(AMINO_ACIDS) if e_vec[i] > 0.10}

        def get_jaccard(s1, s2):
            u = s1.union(s2)
            if not u: return 1.0
            return len(s1.intersection(s2)) / len(u)

        def get_coverage(pref_set, full_vec):
            return sum(full_vec[AMINO_ACIDS.index(aa)] for aa in pref_set)

        results.append({
            'site': site,
            'p_pearson': p_corr,
            'p_spearman': p_spear,
            'p_jsd': p_jsd,
            'p_jaccard': get_jaccard(p_pref, d_pref),
            'p_coverage': get_coverage(p_pref, d_vec),
            'm_pearson': m_corr,
            'm_spearman': m_spear,
            'm_jsd': m_jsd,
            'm_jaccard': get_jaccard(m_pref, d_pref),
            'm_coverage': get_coverage(m_pref, d_vec),
            'e_pearson': e_corr,
            'e_spearman': e_spear,
            'e_jsd': e_jsd,
            'e_jaccard': get_jaccard(e_pref, d_pref),
            'e_coverage': get_coverage(e_pref, d_vec)
        })

        res_df = pd.DataFrame(results)
        print(f"\nAnalyzed {len(res_df)} variable sites.")

        print("\n--- Summary Comparison ---")
        print(f"{'Metric':<15} {'PRIME':<10} {'MEME':<10} {'ESM2':<10}")
        print("-" * 55)

        metrics = ['pearson', 'spearman', 'jsd', 'jaccard', 'coverage']
        labels = ['Mean Pearson R', 'Mean Spearman R', 'Mean JSD', 'Mean Jaccard', 'Mean Coverage']

        for m, label in zip(metrics, labels):
            pm = res_df[f'p_{m}'].mean()
            mm = res_df[f'm_{m}'].mean()
            em = res_df[f'e_{m}'].mean()
            print(f"{label:<15} {pm:.4f}     {mm:.4f}     {em:.4f}")



    # Significance test (Wilcoxon signed-rank) vs ESM

    _, p_esm_pearson = scipy.stats.wilcoxon(res_df['p_pearson'], res_df['e_pearson'])

    _, p_esm_jsd = scipy.stats.wilcoxon(res_df['p_jsd'], res_df['e_jsd'])

    

    print(f"\nPRIME vs ESM P-value (Pearson): {p_esm_pearson:.3e}")

    print(f"PRIME vs ESM P-value (JSD):     {p_esm_jsd:.3e}")



if __name__ == "__main__":
    main()
