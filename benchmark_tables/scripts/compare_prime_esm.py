
import os
import json
import torch
import numpy as np
from Bio import SeqIO
from sklearn.decomposition import PCA
from scipy.stats import spearmanr
import pandas as pd

def get_prime_site_data(json_path):
    with open(json_path) as f:
        data = json.load(f)
    headers = [h[0] for h in data["MLE"]["headers"]]
    header_descs = [h[1] for h in data["MLE"]["headers"]]
    prop_map = {}
    known_props = {
        "Hydrophobicity_KyteDoolittle": "Hydrophobicity",
        "Volume_Angstrom3": "Volume",
        "Isoelectric_Point_pI": "Isoelectric Pt",
        "AlphaHelix_Propensity_ChouFasman": "Alpha Helix",
        "BetaSheet_Propensity_ChouFasman": "Beta Sheet"
    }
    for i, (name, desc) in enumerate(zip(headers, header_descs)):
        if "Importance for" in desc:
            for kp, short_name in known_props.items():
                if kp in desc:
                    prop_map[short_name] = i
                    break
    site_rows = data["MLE"]["content"]["0"]
    n_sites = len(site_rows)
    lambda_matrix = np.zeros((n_sites, len(prop_map)))
    prop_names = list(prop_map.keys())
    for s_idx, row in enumerate(site_rows):
        for p_idx, prop in enumerate(prop_names):
            col_idx = prop_map[prop]
            lambda_matrix[s_idx, p_idx] = row[col_idx]
    return lambda_matrix, prop_names

def get_alignment_mapping(aln_path):
    if aln_path.endswith(".nex"):
        with open(aln_path, 'r') as f:
            line = f.readline().strip()
            if line.startswith(">"): fmt = "fasta"
            elif line and line[0].isdigit(): fmt = "phylip"
            else: fmt = "nexus"
    else: fmt = "fasta"
    try:
        aln = list(SeqIO.parse(aln_path, fmt))
    except: return None
    if not aln: return None
    ref_seq = str(aln[0].seq)
    unique_chars = set(ref_seq.upper())
    is_nucleotide = unique_chars.issubset(set("ACGTU-N?"))
    res_to_aln = []
    if is_nucleotide:
        n_codons = len(ref_seq) // 3
        for j in range(n_codons):
            if ref_seq[j*3 : j*3+3] not in ["---", "???"]:
                res_to_aln.append(j)
    else:
        for j, char in enumerate(ref_seq):
            if char not in "-?": res_to_aln.append(j)
    return res_to_aln

def analyze_dataset(name, aln_path, json_path, esm_path):
    if not (os.path.exists(aln_path) and os.path.exists(json_path) and os.path.exists(esm_path)):
        return None
    lambdas, prop_names = get_prime_site_data(json_path)
    mapping = get_alignment_mapping(aln_path)
    if mapping is None: return None
    try:
        esm_emb = torch.load(esm_path).numpy()
    except: return None
    if len(mapping) != esm_emb.shape[0]:
        if abs(len(mapping) - esm_emb.shape[0]) <= 1:
             min_len = min(len(mapping), esm_emb.shape[0])
             mapping = mapping[:min_len]; esm_emb = esm_emb[:min_len]
        else: return None
    if max(mapping) >= lambdas.shape[0]: return None
    lambdas_filtered = lambdas[mapping]
    pca = PCA(n_components=5)
    esm_pcs = pca.fit_transform(esm_emb)
    corrs = np.zeros((len(prop_names), 5))
    for i in range(len(prop_names)):
        for j in range(5):
            rho, _ = spearmanr(lambdas_filtered[:, i], esm_pcs[:, j])
            corrs[i, j] = rho
    return corrs, prop_names

def main():
    bench_dir, res_dir, esm_dir = "bench/data", "bench/prime-results", "bench/embeddings"
    datasets = [f.replace(".pt", "") for f in os.listdir(esm_dir) if f.endswith(".pt")]
    all_corrs = []
    for ds in datasets:
        aln_file = next((os.path.join(bench_dir, ds + ext) for ext in [".nex", ".fas"] if os.path.exists(os.path.join(bench_dir, ds + ext))), None)
        json_file = next((os.path.join(res_dir, cand) for cand in [f"{ds}.nex.5PROP.PRIME.json", f"{ds}.5PROP.PRIME.json", f"{ds}.nex.PRIME.json"] if os.path.exists(os.path.join(res_dir, cand))), None)
        esm_file = os.path.join(esm_dir, f"{ds}.pt")
        if aln_file and json_file:
            res = analyze_dataset(ds, aln_file, json_file, esm_file)
            if res:
                corrs, prop_names = res
                # Max absolute correlation across TOP 5 PCs
                max_corrs = np.max(np.abs(corrs), axis=1)
                row = {"Dataset": ds}
                for p, val in zip(prop_names, max_corrs): row[p] = val
                all_corrs.append(row)
    if all_corrs:
        df = pd.DataFrame(all_corrs)
        df.to_csv("bench/prime_esm_correlations.csv", index=False)
        print("Updated Correlations (Top 5 PCs):")
        print(df.describe())

if __name__ == "__main__":
    main()
