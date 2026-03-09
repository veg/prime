
import os
import json
import numpy as np

# Patch for Biopython compatibility with newer NumPy
if not hasattr(np, 'int'):
    np.int = int

import pandas as pd
from Bio import PDB
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Align import PairwiseAligner
from Bio.PDB.SASA import ShrakeRupley
import warnings

# Suppress PDB warnings
warnings.simplefilter('ignore', PDB.PDBExceptions.PDBConstructionWarning)

# --- Configuration ---
PDB_DIR = "bench/pdb"
RESULTS_DIR = "bench/prime-results"
DATA_DIR = "bench/data"

os.makedirs(PDB_DIR, exist_ok=True)

# Mapping: Dataset Name -> (PDB_ID, Chain_ID)
PDB_MAP = {
    "adh": ("1A4U", "A"),
    "adora3": ("8J2Y", "R"), # A3AR
    "bglobin": ("2HHB", "B"),
    "camelid": ("1MEL", "A"),
    "ENCenv": ("1SVB", "A"),
    "flavNS5": ("2J7U", "A"),
    "HepatitisD": ("1A92", "A"),
    "HIV_RT": ("1RTD", "A"),
    "HIVvif": ("4N9F", "A"),
    "IAV-human-H1N1-HA": ("1RU7", "A"),
    "InfluenzaA": ("4FNK", "A"),
    "lysin": ("2LIS", "A"),
    "lysozyme": ("1LZ1", "A"),
    "rbcL": ("1RXO", "L"), # Large subunit
    "rbp3": ("1HBP", "A"),
    "SARS-CoV-2-spike": ("6VXX", "A"),
    "yokoyama.rh1.cds.mod.1-990": ("1U19", "A")
}

# Max SASA for RSA normalization (Tien et al. 2013, theoretical max)
MAX_SASA = {
    "A": 121.0, "R": 265.0, "N": 187.0, "D": 187.0, "C": 148.0, "E": 187.0,
    "Q": 214.0, "G": 97.0,  "H": 216.0, "I": 195.0, "L": 191.0, "K": 230.0,
    "M": 203.0, "F": 228.0, "P": 154.0, "S": 143.0, "T": 163.0, "W": 264.0,
    "Y": 255.0, "V": 165.0
}

PROP_INDICES = {
    "AlphaHelix": 11,
    "BetaSheet": 14,
    "Hydrophobicity": 17,
    "Isoelectric": 20,
    "Volume": 23
}

def fetch_pdb(pdb_id, output_dir):
    pdb_file = os.path.join(output_dir, f"{pdb_id}.pdb")
    if not os.path.exists(pdb_file):
        print(f"Downloading {pdb_id}...")
        url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
        cmd = f"curl -s -o {pdb_file} {url}"
        os.system(cmd)
        
        # Check if download succeeded
        if not os.path.exists(pdb_file) or os.path.getsize(pdb_file) < 100:
            print(f"Failed to download {pdb_id} or file empty.")
            if os.path.exists(pdb_file): os.remove(pdb_file)
            return None
            
    return pdb_file

def get_pdb_sequence_and_sasa(structure, chain_id):
    sr = ShrakeRupley()
    sr.compute(structure, level="R")
    
    residues = []
    sasa_values = []
    res_indices = [] # PDB residue numbers
    
    chain = structure[0][chain_id]
    
    for res in chain:
        if PDB.is_aa(res):
            resname = res.get_resname()
            # Convert 3-letter to 1-letter
            try:
                aa = PDB.Polypeptide.three_to_one(resname)
            except KeyError:
                continue # Skip non-standard
            
            residues.append(aa)
            sasa_values.append(res.sasa)
            res_indices.append(res.id[1])
            
    return "".join(residues), sasa_values, res_indices

def get_nexus_sequence(nexus_file):
    try:
        # Use parse instead of read to handle multiple sequences
        iterator = SeqIO.parse(nexus_file, "nexus")
        first_record = next(iterator, None)
        if first_record:
            return str(first_record.seq)
        else:
            print(f"Warning: No sequences found in {nexus_file}")
            return None
    except Exception as e:
        print(f"Error reading NEXUS {nexus_file}: {e}")
        return None

def process_dataset(dataset_name, pdb_info):
    pdb_id, chain_id = pdb_info
    
    # Files
    prime_file = os.path.join(RESULTS_DIR, f"{dataset_name}.nex.5PROP.PRIME.json")
    nexus_file = os.path.join(DATA_DIR, f"{dataset_name}.nex")
    
    if not os.path.exists(prime_file):
        print(f"PRIME file not found: {prime_file}")
        return []
    
    # 1. Get PRIME Data
    with open(prime_file) as f:
        json_data = json.load(f)
    
    prime_sites = json_data['MLE']['content']['0']
    num_sites = len(prime_sites)
    
    # 2. Get PDB Data
    pdb_path = fetch_pdb(pdb_id, PDB_DIR)
    parser = PDB.PDBParser()
    try:
        structure = parser.get_structure(pdb_id, pdb_path)
    except Exception as e:
        print(f"Error parsing PDB {pdb_id}: {e}")
        return []
    
    try:
        pdb_seq, pdb_sasa, pdb_res_indices = get_pdb_sequence_and_sasa(structure, chain_id)
    except KeyError:
        print(f"Chain {chain_id} not found in PDB {pdb_id}")
        return []
    except Exception as e:
        print(f"Error processing PDB {pdb_id}: {e}")
        return []

    # 3. Get Alignment Sequence
    msa_seq = get_nexus_sequence(nexus_file)
    if not msa_seq:
        print(f"Could not read sequence from {nexus_file}")
        return []
    
    # Translate MSA seq to protein if it looks like DNA (length check)
    if len(msa_seq) > len(pdb_seq) * 2: 
        msa_seq_aa = str(Seq(msa_seq).translate(stop_symbol="X"))
    else:
        msa_seq_aa = msa_seq

    print(f"Dataset: {dataset_name} | MSA Len: {len(msa_seq_aa)} | PDB Len: {len(pdb_seq)}")

    # Align MSA_AA to PDB_AA
    aligner = PairwiseAligner()
    aligner.mode = 'global'
    alignments = aligner.align(msa_seq_aa, pdb_seq)
    alignment = alignments[0]
    
    print(f"  Alignment Score: {alignment.score}")
    
    # Map PRIME sites (MSA indices) to PDB SASA (PDB indices)
    aligned_msa = alignment[0] # String with gaps
    aligned_pdb = alignment[1] # String with gaps
    
    msa_cursor = 0 # Points to index in original msa_seq_aa
    pdb_cursor = 0 # Points to index in original pdb_seq
    
    mapped_data = []
    
    for char_msa, char_pdb in zip(aligned_msa, aligned_pdb):
        is_gap_msa = (char_msa == '-')
        is_gap_pdb = (char_pdb == '-')
        
        if not is_gap_msa and not is_gap_pdb:
            # Match (or mismatch) - residues aligned
            if msa_cursor < num_sites:
                # Get PRIME data
                row = prime_sites[msa_cursor]
                
                # Get PDB data
                sasa = pdb_sasa[pdb_cursor]
                res_name = pdb_seq[pdb_cursor]
                
                # Compute RSA
                max_s = MAX_SASA.get(res_name, 200.0) # Fallback
                rsa = sasa / max_s
                
                site_data = {
                    "Dataset": dataset_name,
                    "Site": msa_cursor + 1,
                    "PDB_Res": res_name,
                    "PDB_Index": pdb_res_indices[pdb_cursor],
                    "RSA": rsa,
                    "SASA": sasa
                }
                
                # Add Lambdas
                for prop, idx in PROP_INDICES.items():
                    site_data[f"Lambda_{prop}"] = row[idx]
                
                mapped_data.append(site_data)
        
        if not is_gap_msa:
            msa_cursor += 1
        if not is_gap_pdb:
            pdb_cursor += 1
    
    print(f"  Mapped {len(mapped_data)} sites.")
    return mapped_data

all_data = []

print("Starting PDB Analysis...")
for name, pdb_info in PDB_MAP.items():
    print(f"Processing {name} -> {pdb_info}...")
    try:
        data = process_dataset(name, pdb_info)
        all_data.extend(data)
        print(f"  Mapped {len(data)} sites.")
    except Exception as e:
        print(f"  Failed: {e}")

df = pd.DataFrame(all_data)
df.to_csv("structural_constraints.csv", index=False)
print("Analysis complete. Saved to structural_constraints.csv")
