"""Record Example headings, source images and RDKit handling for three compounds."""
from pathlib import Path
from hashlib import sha256
import html
import re
import numpy as np
import pandas as pd
from rdkit import Chem
from molbind import ROOT, parse, vector

source = ROOT/'data/raw/patents/US11453683B1.html'
page = source.read_text()
errors = pd.read_csv(ROOT/'study/21-assay-errors.csv')
rows = []
for number in [83,381,50]:
    hit = re.search(r'<heading[^>]*>EXAMPLE '+str(number)+r'</heading>', page)
    next_example = re.search(r'<heading[^>]*>EXAMPLE \d+</heading>', page[hit.end():])
    section = page[hit.end():hit.end()+next_example.start()]
    text = ' '.join(html.unescape(re.sub('<[^>]+>',' ',section)).split())
    urls = list(dict.fromkeys(re.findall(r'https://patentimages[^"]+\.png',section)))
    row = errors[errors['BindingDB Ligand Name'].str.contains(
        'Example '+str(number)+r'(?:$|::)',regex=True)].iloc[0]
    smiles = row['Ligand SMILES']
    image = ROOT/f'data/raw/patents/structure_checks/example{number}.png'
    mol = parse(smiles)
    checks = dict(example=number,reactant_id=row['BindingDB Reactant_set_id'],
        source_structure=urls[0],image_sha256=sha256(image.read_bytes()).hexdigest(),
        smiles=smiles,centers=str(Chem.FindMolChiralCenters(mol,includeUnassigned=True)),
        r_marker='|r|' in smiles,
        r_changes_features=not np.array_equal(vector(mol),vector(parse(smiles.split(' |')[0]))),
        source_excerpt=text[:250],racemic_trans='racemic, trans' in text,
        tfa_salt='TFA salt' in text)
    rows.append(checks)
pd.DataFrame(rows).to_csv(ROOT/'study/22-structure-check.csv',index=False)
print(pd.DataFrame(rows)[['example','r_marker','r_changes_features','racemic_trans','tfa_salt']].to_string(index=False))
