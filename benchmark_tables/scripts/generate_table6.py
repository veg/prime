import sqlite3
import json
import os

conn_res = sqlite3.connect('data/results.db')
res = conn_res.execute('SELECT dataset_name, num_sites, total_tree_length FROM summary').fetchall()
res_dict = {r[0]: r[1:] for r in res}

# mapping: display_name -> (file_base_for_json, db_key)
dataset_mapping = {
    'Primate Lysozyme': ('lysozyme', 'lysozyme'),
    'SARS-CoV-2 S': ('SARS-CoV-2-spike', 'SARS-CoV-2-spike'),
    'HIV vif': ('HIVvif', 'HIVvif'),
    'SWS1 Opsin (Bats)': ('Fig4E', 'Fig4E'),
    'Mam. $\beta$-globin': ('bglobin', 'bglobin'),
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
    'Alpha-Helix': 'AlphaHelix_Propensity_ChouFasman',
    'Beta-Sheet': 'BetaSheet_Propensity_ChouFasman'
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
        if p < 0.001: stars = '***'
        elif p < 0.01: stars = '**'
        elif p < 0.05: stars = '*'
    
    s = f'{val:.2f}'
    if stars:
        color = 'blue' if val >= 0 else 'red'
        return r'\textcolor{' + color + r'}{\textbf{' + s + r'}' + stars + r'}'
    return s

for _, file_base, display_name in data_to_sort:
    path = f'data/5prop/{file_base}.nex.PRIME.json'
    if not os.path.exists(path):
         path = f'data/5prop/{file_base}.PRIME.json'
    
    row_vals = []
    if os.path.exists(path):
        with open(path) as f:
            data = json.load(f)
        fits = data.get('fits', {}).get('Codon model', {}).get('Rate Distributions', {})
        tests = data.get('test results', {})
        
        for p_label in ['Hydrophobicity', 'Volume', 'Isoelectric Pt', 'Alpha-Helix', 'Beta-Sheet']:
            key = prop_map[p_label]
            actual_key = next((k for k in fits if key in k), None)
            val = fits.get(actual_key) if actual_key else None
            
            test_key = next((k for k in tests if key in k), None)
            p = tests.get(test_key, {}).get('p-value') if test_key else None
            
            row_vals.append(format_val(val, p))
    else:
        row_vals = ['-'] * 5
        
    print(f'{display_name} & {" & ".join(row_vals)} \\')