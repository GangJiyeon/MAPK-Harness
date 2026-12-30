"""Run from the repository root with the app environment; public structure/ligand screen."""
import json,urllib.request,time
from pathlib import Path
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold
import pandas as pd
root=Path('data/raw/g12d_structures');root.mkdir(parents=True,exist_ok=True)
target=pd.read_csv('data/processed/v4_candidate/dataset_binding.csv')
target=target[(target['Patent Number']=='US11453683')&(target.ENTRYID_ASSAYID=='10844_2')].scaffold.value_counts().idxmax()
cache={};records=[]
def get(path):
 with urllib.request.urlopen('https://data.rcsb.org/rest/v1/core/'+path,timeout=20) as f:return json.load(f)
for code in ['7RPZ','7RT1','7RT2','7RT3','7RT4','7RT5']:
 try:
  entry=get('entry/'+code)
  for n in entry['rcsb_entry_container_identifiers'].get('non_polymer_entity_ids',[]):
   entity=get('nonpolymer_entity/'+code+'/'+n);lig=entity['pdbx_entity_nonpoly']['comp_id']
   if lig in ['GDP','GTP','MG','GCP']:continue
   if lig not in cache:cache[lig]=get('chemcomp/'+lig)
   c=cache[lig];desc=c.get('rcsb_chem_comp_descriptor',{});smiles=desc.get('SMILES_stereo') or desc.get('SMILES')
   if not smiles:continue
   m=Chem.MolFromSmiles(smiles)
   if not m or m.GetNumHeavyAtoms()<20:continue
   scaffold=MurckoScaffold.MurckoScaffoldSmiles(mol=m)
   record=dict(pdb=code,ligand_id=lig,smiles=smiles,scaffold=scaffold,matches_selected_series=scaffold==target,title=entry['struct']['title'])
   records.append(record);print(code,lig,'matches',scaffold==target,flush=True)
 except Exception as e:print(code,type(e).__name__,flush=True)
(root/'ligand-screen.json').write_text(json.dumps(records,indent=2)+'\n')

pdb=root/'7RPZ.pdb'
if not pdb.exists():
 with urllib.request.urlopen('https://files.rcsb.org/download/7RPZ.pdb',timeout=20) as response:pdb.write_bytes(response.read())
