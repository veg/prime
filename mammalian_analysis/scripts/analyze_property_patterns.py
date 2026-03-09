
import sqlite3
import json
import pandas as pd
import numpy as np
from collections import Counter

def benjamini_hochberg_cutoff(p_values, alpha=0.05):
    """
    Returns the p-value threshold for FDR control.
    """
    p_values = np.array(p_values)
    n = len(p_values)
    if n == 0: return 0.0
    
    sorted_p = np.sort(p_values)
    ranks = np.arange(1, n + 1)
    critical_values = (ranks / n) * alpha
    
    pass_condition = sorted_p <= critical_values
    if not np.any(pass_condition):
        return 0.0
        
    cutoff_index = np.max(np.where(pass_condition))
    return sorted_p[cutoff_index]

def main():
    conn = sqlite3.connect("mammalian120/results.db")
    c = conn.cursor()
    
    # 1. Fetch Data
    print("Fetching data...")
    # Get gene list first (filtered)
    c.execute("SELECT gene FROM genes WHERE sites >= 50 AND sequences >= 10 AND tree_length <= 100")
    valid_genes = set(row[0] for row in c.fetchall())
    
    # Get fits
    c.execute("SELECT gene, params, test_results FROM fits WHERE model = 'PRIME'")
    rows = c.fetchall()
    
    # Store data for processing
    # Structure: gene -> {prop: {'p': val, 'lambda': val}}
    gene_data = {}
    
    props_order = ["Hydrophobicity", "Volume", "Isoelectric", "AlphaHelix", "BetaSheet"]
    # Mapping for keys
    keys_map = {
        "Hydrophobicity": "Hydrophobicity",
        "Volume": "Volume",
        "Isoelectric": "Isoelectric",
        "AlphaHelix": "AlphaHelix",
        "BetaSheet": "BetaSheet"
    }
    
    # Lists for FDR calculation
    p_lists = {p: [] for p in props_order}
    
    for gene, params_json, tests_json in rows:
        if gene not in valid_genes: continue
        
        try:
            params = json.loads(params_json)
            tests = json.loads(tests_json)
            
            gene_entry = {}
            
            for p in props_order:
                # Find lambda
                # Key format: "Importance factor for property Hydrophobicity_KyteDoolittle"
                # Find p-value
                
                l_val = 0.0
                p_val = 1.0
                
                # Search params
                for k, v in params.items():
                    if keys_map[p] in k:
                        l_val = v
                        break
                
                # Search tests
                for k, v in tests.items():
                    if keys_map[p] in k:
                        p_val = v.get("p-value", 1.0)
                        break
                
                gene_entry[p] = {'l': l_val, 'p': p_val}
                p_lists[p].append(p_val)
                
            gene_data[gene] = gene_entry
            
        except Exception as e:
            continue
            
    # 2. Calculate FDR Cutoffs
    print("Calculating FDR thresholds...")
    cutoffs = {}
    for p in props_order:
        cutoffs[p] = benjamini_hochberg_cutoff(p_lists[p], alpha=0.05)
        print(f"  {p}: p <= {cutoffs[p]:.4e}")
        
    # 3. Discretize
    print("Discretizing profiles...")
    
    patterns = []
    matrix_data = []
    
    for gene, entry in gene_data.items():
        vector = []
        for p in props_order:
            val = 0
            if entry[p]['p'] <= cutoffs[p]:
                if entry[p]['l'] > 0:
                    val = 1
                elif entry[p]['l'] < 0:
                    val = -1
            vector.append(val)
        
        patterns.append(tuple(vector))
        matrix_data.append(vector)
        
    # 4. Analyze Patterns
    counts = Counter(patterns)
    total = len(patterns)
    
    print(f"\nTotal Genes Analyzed: {total}")
    print(f"Unique Patterns: {len(counts)}")
    print("\nTop 20 Patterns (Hydro, Vol, Iso, Helix, Sheet):")
    print("   [H, V, I, A, B] : Count (Percent)")
    
    sorted_patterns = sorted(counts.items(), key=lambda item: item[1], reverse=True)
    for pat, count in sorted_patterns[:20]:
        pat_str = str(list(pat))
        perc = (count / total) * 100
        print(f"   {pat_str} : {count:5} ({perc:4.1f}%)")
        
    # 5. Correlations
    print("\nPairwise Correlations (Pearson on -1,0,1):")
    df = pd.DataFrame(matrix_data, columns=props_order)
    corr = df.corr()
    print(corr.round(2))
    
    # Save for plotting
    # We'll save the top 20 patterns to CSV for R plotting
    with open("mammalian120/top_patterns.csv", "w") as f:
        f.write("Pattern,Count,Percentage\n")
        for pat, count in sorted_patterns[:20]:
            # Format pattern as string "H+ V+ I- ..."
            # Or just raw
            # Let's make a readable label
            labels = []
            for i, val in enumerate(pat):
                code = ""
                if val == 1: code = "+"
                elif val == -1: code = "-"
                else: code = "0"
                labels.append(code)
            label_str = "".join(labels)
            perc = (count / total) * 100
            f.write(f"{label_str},{count},{perc}\n")

if __name__ == "__main__":
    main()
