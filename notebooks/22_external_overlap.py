"""Metadata-only audit of the ChEMBL and PubChem snapshot in data/extcheck."""
import json
from pathlib import Path
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
from rdkit.Chem.MolStandardize import rdMolStandardize as std
RDLogger.DisableLog('rdApp.warning')
root=Path('data/extcheck')
def read(p):
    return json.loads(p.read_text())
pc={v['assaysourceid']:v for p in root.glob('pc*.json') for k,v in read(p)['result'].items() if k!='uids'}
docs={r['document_chembl_id']:r for r in read(root/'docs.json')['documents']}
acts=pd.DataFrame([v for p in sorted(root.glob('act*.json')) for v in read(p)['activities']])
assert len(pc)==1090 and acts.activity_id.nunique()==len(acts)==3461
ex=set('4021570 4021571 4837101 5047307 5136563 5256826 5374156 6091452 6181356'.split())
bind={'4845550','5256825','5738512'}
def keys(s):
    m=Chem.MolFromSmiles(s)
    if not m: raise ValueError('unparsed SMILES')
    m=std.Uncharger().uncharge(std.LargestFragmentChooser().choose(m))
    return Chem.MolToSmiles(m),Chem.MolToInchiKey(m).split('-')[0],MurckoScaffoldSmiles(mol=m)
def structures(s):
    return pd.DataFrame([keys(x) for x in s],columns=['structure','connectivity','scaffold'])
base=structures(pd.read_csv('data/processed/dataset_biochem.csv')['Ligand SMILES'])
local=pd.read_csv('data/processed/g12d_assay_classified.csv',low_memory=False)
pool=structures(local['Ligand SMILES'].drop_duplicates())
print('base',base.nunique())
t=acts[(acts.standard_relation=='=')&(acts.standard_units=='nM')&acts.assay_chembl_id.str[6:].isin(ex|bind)].copy().reset_index(drop=True)
t['source']=t.document_chembl_id.map(lambda x:docs[x]['patent_id'] or docs[x]['doi'])
t['aid']=t.assay_chembl_id.map(lambda x:pc.get(x,{}).get('aid','1806843' if x=='CHEMBL5738512' else ''))
t['type']=t.assay_chembl_id.map(lambda x:'exchange' if x[6:] in ex else 'binding')
t=pd.concat([t,structures(t.canonical_smiles)],axis=1)
for col in base:
    t['seen_'+col]=t[col].isin(base[col])
t['seen_pool']=t.connectivity.isin(pool.connectivity)
raw=pd.read_csv('data/processed/kras_classified.csv',low_memory=False)
known=set(raw['Ligand InChI Key'].str[:14])
known.update(keys(x)[1] for x in raw['Ligand SMILES'].dropna().unique() if Chem.MolFromSmiles(x))
t['seen_kras']=t.connectivity.isin(known)
t['candidate']=~t.seen_pool & ~t.seen_scaffold & ~t.seen_kras
t['structure_group']=pd.factorize(t.structure,sort=True)[0]+1
r=t[t.candidate]
print('strict',len(r),r.structure.nunique(),r.connectivity.nunique(),r.scaffold.nunique(),r.source.nunique(),r.groupby('type').structure.nunique())
print('combined',t.structure.nunique(),t[~t.seen_structure].structure.nunique(),t[~t.seen_scaffold].structure.nunique())
for name,b in t.groupby(t.assay_chembl_id=='CHEMBL5738512'):
    print(name,len(b),b.structure.nunique(),b.connectivity.nunique(),b.scaffold.nunique())
    for col in ['structure','connectivity','scaffold','pool']:
        r=b[~b['seen_'+col]]
        print('new',col,len(r),r.structure.nunique(),r.connectivity.nunique(),r.scaffold.nunique())
    print('fresh',b[~b.seen_pool & ~b.seen_scaffold].structure.nunique())
print(t.groupby(['source','aid','type']).size())
t.drop(columns=['canonical_smiles','structure','connectivity','scaffold']).to_csv('study/01-external-ids.csv',index=False)
