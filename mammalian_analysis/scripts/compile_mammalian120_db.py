
import sqlite3
import json
import os
import glob
import time

DB_PATH = "mammalian120/results.db"
DIRS = {
    "MG94": "mammalian120/MG94",
    "CORA": "mammalian120/cora",
    "PRIME": "mammalian120/PRIME-5PROP",
    "BS-PRIME": "mammalian120/BS-PRIME",
    "BUSTED": "mammalian120/BUSTED"
}
SUFFIXES = {
    "MG94": ".MG94.json",
    "CORA": ".CORA.json",
    "PRIME": ".PRIME.json",
    "BS-PRIME": ".PRIME.json",
    "BUSTED": ".BUSTED.json"
}

def init_db():
    conn = sqlite3.connect(DB_PATH)
    c = conn.cursor()
    c.execute('''CREATE TABLE IF NOT EXISTS genes (
        gene TEXT PRIMARY KEY,
        sequences INTEGER,
        sites INTEGER,
        tree_length REAL,
        last_updated REAL
    )''')
    c.execute('''CREATE TABLE IF NOT EXISTS fits (
        gene TEXT,
        model TEXT,
        logl REAL,
        aicc REAL,
        params JSON,
        test_results JSON,
        PRIMARY KEY (gene, model),
        FOREIGN KEY(gene) REFERENCES genes(gene)
    )''')
    conn.commit()
    return conn

def get_gene_name(filename, model):
    suffix = SUFFIXES[model]
    if filename.endswith(suffix):
        return filename[:-len(suffix)]
    return None

def parse_json(filepath):
    try:
        with open(filepath, 'r') as f:
            return json.load(f)
    except:
        return None

def extract_fit_info(data, model):
    if not data: return None
    
    # Input
    inp = data.get("input", {})
    seqs = inp.get("number of sequences")
    sites = inp.get("number of sites")
    
    # Fit
    fit = data.get("fits", {}).get("Codon model")
    if not fit:
        fit = data.get("fits", {}).get("Unconstrained model")
    if not fit: return None
    
    logl = fit.get("Log Likelihood")
    aicc = fit.get("AIC-c")
    
    # Params
    rate_dist = fit.get("Rate Distributions", {})
    params = {}
    
    # Extract dN/dS or rate params
    for k, v in rate_dist.items():
        # Keep everything for now, or filter?
        # Filter for key parameters
        if "rate" in k or "Importance" in k:
            params[k] = v
            
    # Tree Length (sum of nucleotide GTR)
    tl = 0.0
    branches = data.get("branch attributes", {}).get("0", {})
    for b_data in branches.values():
        if isinstance(b_data, dict):
            tl += b_data.get("Nucleotide GTR", 0.0)
            
    # Test results (PRIME only mostly)
    tests = data.get("test results", {})
    
    return {
        "seqs": seqs,
        "sites": sites,
        "logl": logl,
        "aicc": aicc,
        "params": params,
        "tests": tests,
        "tl": tl
    }

def main():
    conn = init_db()
    
    # scan files
    gene_files = {} # gene -> {model: filepath}
    file_mtimes = {} # gene -> max_mtime
    
    print("Scanning directories...")
    for model, d in DIRS.items():
        if not os.path.exists(d): continue
        for fname in os.listdir(d):
            if fname.endswith(".json"):
                gene = get_gene_name(fname, model)
                if gene:
                    if gene not in gene_files:
                        gene_files[gene] = {}
                        file_mtimes[gene] = 0
                    fpath = os.path.join(d, fname)
                    gene_files[gene][model] = fpath
                    mtime = os.path.getmtime(fpath)
                    if mtime > file_mtimes[gene]:
                        file_mtimes[gene] = mtime

    print(f"Found {len(gene_files)} genes.")
    
    c = conn.cursor()
    
    count = 0
    for gene, files in gene_files.items():
        # Check if all models are in DB and files haven't changed
        c.execute("SELECT last_updated FROM genes WHERE gene=?", (gene,))
        row = c.fetchone()
        
        c.execute("SELECT count(model) FROM fits WHERE gene=?", (gene,))
        existing_models = c.fetchone()[0]
        
        if existing_models == len(DIRS) and row and row[0] >= file_mtimes[gene]:
            continue
            
        # Process gene
        count += 1
        if count % 100 == 0:
            print(f"Processing gene {count}...")
            
        gene_info = {"seqs": None, "sites": None, "tl": None}
        
        # Load and validate
        for model in ["MG94", "CORA", "PRIME", "BS-PRIME", "BUSTED"]:
            if model in files:
                data = parse_json(files[model])
                info = extract_fit_info(data, model)
                
                if info:
                    # Validation
                    if gene_info["seqs"] is None:
                        gene_info["seqs"] = info["seqs"]
                        gene_info["sites"] = info["sites"]
                        gene_info["tl"] = info["tl"]
                    else:
                        if info["seqs"] != gene_info["seqs"] or info["sites"] != gene_info["sites"]:
                            print(f"Warning: Dimension mismatch for {gene} in {model}")
                            
                    # Update Tree Length logic: use MG94 if available, else first
                    if model == "MG94":
                        gene_info["tl"] = info["tl"]
                        
                    # Insert Fit
                    c.execute("INSERT OR REPLACE INTO fits (gene, model, logl, aicc, params, test_results) VALUES (?,?,?,?,?,?)",
                              (gene, model, info["logl"], info["aicc"], json.dumps(info["params"]), json.dumps(info["tests"])))
        
        # Update Genes table
        c.execute("INSERT OR REPLACE INTO genes (gene, sequences, sites, tree_length, last_updated) VALUES (?,?,?,?,?)",
                  (gene, gene_info["seqs"], gene_info["sites"], gene_info["tl"], time.time()))
        
    conn.commit()
    conn.close()
    print("Database updated.")

if __name__ == "__main__":
    main()
