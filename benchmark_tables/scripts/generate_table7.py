
import sqlite3
import json
import os

conn_res = sqlite3.connect('bench/results.db')
res = conn_res.execute('SELECT dataset_name, num_sites, total_tree_length FROM summary').fetchall()
res_dict = {r[0]: r[1:] for r in res}

# mapping: display_name -> (file_base_for_json, db_key)
dataset_mapping = {
    'Primate Lysozyme': ('lysozyme', 'lysozyme'),
    'SARS-CoV-2 S': ('SARS-CoV-2-spike', 'SARS-CoV-2-spike'),
    'HIV vif': ('HIVvif', 'HIVvif'),
    'SWS1 Opsin (Bats)': ('Fig4E', 'Fig4E'),
    r'Mam. $\beta$-globin': ('bglobin', 'bglobin'),
    'Sperm lysin': ('lysin', 'lysin'),
    'Hepatitis D Ag': ('HepatitisD', 'HepatitisD'),
    'Drosophila adh': ('adh', 'adh'),
    'Encephalitis env': ('ENCenv', 'ENCenv'),
    'IAV H3N2 HA': ('InfluenzaA', 'InfluenzaA'),
    'ADORA3 (Mammals)': ('adora3', 'adora3'),
    'Streptococcus PTS': ('Bacterial_PTS_trehalose_transporter_suIII', 'Bacterial_PTS_trehalose_transporter_suIII'),
    'IAV H1N1 HA': ('IAV-human-H1N1-HA', 'IAV-human-H1N1-HA'),
    'Vertebrate Rhodopsin': ('yokoyama.rh1.cds.mod.1-990', 'yokoyama'),
    'Camelid VHH': ('camelid', 'camelid'),
    'Avian REDIC1': ('REDIC1', 'REDIC1'),
    'Mammalian RBP3': ('rbp3', 'rbp3'),
    'Flavivirus NS5': ('flavNS5', 'flavNS5'),
    'Mammalian VWF': ('vwf', 'vwf'),
    'HIV rt': ('HIV_RT', 'HIV_RT'),
    'rbcL (Plant RuBisCO)': ('rbcL', 'rbcL'),
    'Mammalian Collagen': ('COL1A1', 'COL1A1'),
    'Mammalian COXI': ('COX', 'COX'),
    'Mammalian AMELX': ('AMELX', 'AMELX')
}

prop_map = {
    'Hydrophobicity': 'Hydrophobicity_KyteDoolittle',
    'Volume': 'Volume_Angstrom3',
    'Isoelectric Pt': 'Isoelectric_Point_pI',
    'Alpha Helix': 'AlphaHelix_Propensity_ChouFasman',
    'Beta Sheet': 'BetaSheet_Propensity_ChouFasman'
}

data_to_sort = []
for display_name, (file_base, db_key) in dataset_mapping.items():
    stats = res_dict.get(db_key, (0, 0))
    l, t = stats
    sort_key = l * t
    data_to_sort.append((sort_key, file_base, display_name))

data_to_sort.sort(key=lambda x: x[0])

def format_val(val, p):
    if val is None: return '-'
    stars = ''
    if p is not None:
        if p < 0.05: stars = '' # Table 7 only uses bold for p<0.05
    
    s = f'{val:.2f}'
    if val >= 9.99:
        s = r'10.00^{\dag}'
    
    if p is not None and p < 0.05:
        return r'\textbf{' + s + r'}'
    return s

for _, file_base, display_name in data_to_sort:
    path = f'bench/bs-5prop/{file_base}.nex.PRIME.json'
    if not os.path.exists(path):
         path = f'bench/bs-5prop/{file_base}.PRIME.json'
    
    if os.path.exists(path):
        with open(path) as f:
            data = json.load(f)
        fits = data.get('fits', {}).get('Codon model', {}).get('Rate Distributions', {})
        tests = data.get('test results', {})
        
        w1 = fits.get('Mixture auxiliary weight for category 1', 0)
        w2 = 1.0 - w1
        
        comps = [(w1, 1), (w2, 2)]
        comps.sort(key=lambda x: x[0], reverse=True)

        for comp_idx, (weight, comp_num) in enumerate(comps):
            row_vals = []
            for p_label in ['Hydrophobicity', 'Volume', 'Isoelectric Pt', 'Alpha Helix', 'Beta Sheet']:
                key_suffix = prop_map[p_label] + f' component {comp_num}'
                actual_key = next((k for k in fits if key_suffix in k), None)
                val = fits.get(actual_key) if actual_key else None
                
                test_key = next((k for k in tests if key_suffix in k), None)
                p = tests.get(test_key, {}).get('p-value') if test_key else None
                
                row_vals.append(format_val(val, p))
            
            name_cell = display_name if comp_idx == 0 else ''
            print(f'{name_cell} & {weight:.2f} & {" & ".join(row_vals)} \\')
        print(r'\addlinespace')
    else:
        # Handle missing files if any
        pass
