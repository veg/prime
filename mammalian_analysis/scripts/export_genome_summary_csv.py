import sqlite3
import json
import csv

DB_PATH = "mammalian120/results.db"

def get_hq_genes(c):
    c.execute("""
        SELECT gene FROM genes 
        WHERE sites > 50 
          AND sequences > 10 
          AND tree_length BETWEEN 0.5 AND 50
          AND (SELECT COUNT(DISTINCT model) FROM fits f WHERE f.gene = genes.gene) = 5
    """)
    return [row[0] for row in c.fetchall()]

def main():
    conn = sqlite3.connect(DB_PATH)
    c = conn.cursor()
    hq_genes = get_hq_genes(c)
    print(f"Exporting {len(hq_genes)} genes...")

    with open("mammalian120/genome_wide_summary.csv", "w", newline='') as f:
        writer = csv.writer(f)
        writer.writerow([
            "Gene", "AIC_MG94", "AIC_CORA", "AIC_PRIME", 
            "Delta_PRIME_MG94", "Delta_PRIME_CORA", "Delta_CORA_MG94",
            "Lambda_AlphaHelix", "Lambda_BetaSheet", "Lambda_Hydrophobicity", "Lambda_Isoelectric", "Lambda_Volume"
        ])
        
        count = 0
        for gene in hq_genes:
            c.execute("SELECT model, aicc, params FROM fits WHERE gene=?", (gene,))
            rows = c.fetchall()
            fits = {}
            prime_params = {}
            
            for model, aicc, params_json in rows:
                fits[model] = aicc
                if model == "PRIME":
                    prime_params = json.loads(params_json)
            
            if len(fits) < 3: continue 

            if 'MG94' not in fits or 'CORA' not in fits or 'PRIME' not in fits:
                continue

            delta_prime_mg94 = fits['MG94'] - fits['PRIME'] 
            delta_prime_cora = fits['CORA'] - fits['PRIME'] 
            delta_cora_mg94 = fits['MG94'] - fits['CORA']
            
            # Lambdas
            l_helix = prime_params.get("Importance factor for property AlphaHelix_Propensity_ChouFasman", 0)
            l_sheet = prime_params.get("Importance factor for property BetaSheet_Propensity_ChouFasman", 0)
            l_hydro = prime_params.get("Importance factor for property Hydrophobicity_KyteDoolittle", 0)
            l_pi    = prime_params.get("Importance factor for property Isoelectric_Point_pI", 0)
            l_vol   = prime_params.get("Importance factor for property Volume_Angstrom3", 0)

            writer.writerow([
                gene, fits.get('MG94'), fits.get('CORA'), fits.get('PRIME'),
                delta_prime_mg94, delta_prime_cora, delta_cora_mg94,
                l_helix, l_sheet, l_hydro, l_pi, l_vol
            ])
            count += 1
            
    print(f"Exported {count} rows.")
    conn.close()

if __name__ == "__main__":
    main()
