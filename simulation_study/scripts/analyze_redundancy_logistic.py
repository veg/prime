import os
import json
import glob
import pandas as pd
import numpy as np
import statsmodels.api as sm
from sklearn.metrics import roc_auc_score
import re

BASE_DIR = "2026-power-sims"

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
    data_points = []

    print(f"Analyzing {len(files)} files with manual q-value recomputation...")

    for fp in files:
        if "temp" in fp or "smoke_test" in fp: continue
        if "null_mg94" in fp: continue # Detection power is calculated on ALT sites
        
        try:
            with open(fp, 'r') as f:
                data = json.load(f)
            
            site_data = data["MLE"]["content"]["0"]
            n_sites = len(site_data)
            cut_point = int(n_sites * 0.8)
            
            # 1. Extract omnibus p-values (column 9)
            # Ensure we only take valid rows
            raw_ps = []
            valid_rows = []
            for i, row in enumerate(site_data):
                if len(row) >= 25:
                    raw_ps.append(row[9])
                    valid_rows.append(i)
            
            if not raw_ps: continue
            
            # 2. Recompute q-values per replicate
            is_sig = benjamini_hochberg(raw_ps, alpha=0.10)
            
            # 3. Analyze only ALT sites (last 20%)
            for idx_in_valid, site_idx in enumerate(valid_rows):
                if site_idx >= cut_point:
                    row = site_data[site_idx]
                    subs = int(row[5])
                    naa = int(row[6])
                    
                    if subs > 0 and naa > 0:
                        data_points.append({
                            "Redundancy": subs / naa,
                            "Detected": int(is_sig[idx_in_valid])
                        })
        except:
            continue

    if not data_points:
        print("No valid ALT sites found.")
        return

    df = pd.DataFrame(data_points)
    print(f"Total Alt sites analyzed: {len(df)}")

    # Log-transform redundancy
    df['log_R'] = np.log(df['Redundancy'])

    # --- Logistic Regression ---
    X = sm.add_constant(df['log_R'])
    y = df['Detected']
    
    model = sm.Logit(y, X).fit()
    
    print("\n--- Logistic Regression Results (Manual Recompute q <= 0.10) ---")
    print(model.summary())
    
    preds = model.predict(X)
    auc = roc_auc_score(y, preds)
    print(f"\nArea Under the ROC Curve (AUC): {auc:.4f}")

    print("\nPredicted Probability of Detection:")
    for r in [1.0, 2.0, 3.0, 5.0, 10.0]:
        log_r = np.log(r)
        prob = 1 / (1 + np.exp(-(model.params['const'] + model.params['log_R'] * log_r)))
        print(f"  R = {r:.1f}: {prob:.1%}")

if __name__ == "__main__":
    main()