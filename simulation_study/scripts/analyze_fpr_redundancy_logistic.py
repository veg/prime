import os
import json
import glob
import pandas as pd
import numpy as np
import statsmodels.api as sm
from sklearn.metrics import roc_auc_score
import re

BASE_DIR = "2026-power-sims"

def main():
    files = glob.glob(os.path.join(BASE_DIR, "*/*.PRIME.json"))
    data_points = []

    print(f"Analyzing {len(files)} files for FPR vs. Redundancy...")

    for fp in files:
        if "temp" in fp or "smoke_test" in fp: continue
        is_null_scen = "null_mg94" in fp
        try:
            with open(fp, 'r') as f:
                data = json.load(f)
            site_data = data["MLE"]["content"]["0"]
            n_sites = len(site_data)
            cut_point = int(n_sites * 0.8)
            for i, row in enumerate(site_data):
                if len(row) < 25: continue
                if is_null_scen or i < cut_point:
                    subs = int(row[5])
                    naa = int(row[6])
                    p_val = row[9]
                    if subs > 0 and naa > 0:
                        data_points.append({
                            "R": subs / naa,
                            "Raw_Sig": int(p_val <= 0.05)
                        })
        except:
            continue

    if not data_points:
        print("No valid sites found.")
        return

    df = pd.DataFrame(data_points)
    print(f"Total Null sites analyzed: {len(df)}")

    df['log_R'] = np.log(df['R'])
    X = sm.add_constant(df['log_R'])
    y = df['Raw_Sig']
    
    model = sm.Logit(y, X).fit()
    
    print("\n--- Logistic Regression Results: Raw Sig (p <= 0.05) ~ log(RedundancyRatio) ---")
    print(model.summary())
    
    preds = model.predict(X)
    auc = roc_auc_score(y, preds)
    print(f"\nArea Under the ROC Curve (AUC): {auc:.4f}")

    print("\nPredicted Probability of Raw FPR Detection:")
    for r in [1.0, 2.0, 3.0, 5.0, 10.0, 20.0]:
        log_r = np.log(r)
        prob = 1 / (1 + np.exp(-(model.params['const'] + model.params['log_R'] * log_r)))
        print(f"  R = {r:.1f}: {prob:.1%}")

    df['R_bin'] = pd.cut(df['R'], bins=[0, 1, 2, 3, 5, 10, 20, 100])
    print("\nEmpirical Mean Raw FPR by R-bin:")
    print(df.groupby('R_bin', observed=True)['Raw_Sig'].mean())

if __name__ == "__main__":
    main()