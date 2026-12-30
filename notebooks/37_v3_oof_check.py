"""Validate v3 OOF alignment, leakage, ranking and error slices without refitting."""
from pathlib import Path
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator
from sklearn.metrics import r2_score
from sklearn.model_selection import GroupKFold

root = Path(__file__).resolve().parents[1]
data = root/'data/processed/v3'
df = pd.read_csv(data/'dataset_biochem.csv')
oof = pd.read_csv(data/'gcn_comparison_oof.csv')
rank = pd.read_csv(root/'study/08-ranking.csv')
scores = pd.read_csv(root/'study/08-compare.csv')
assert len(scores)==10 and len(rank)==20
np.testing.assert_array_equal(df.index,oof.row)
np.testing.assert_allclose(df.pIC50,oof.actual)
mols = df['Ligand SMILES'].map(Chem.MolFromSmiles)
fp = list(mols.map(GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True).GetFingerprint))
similarity = np.zeros(len(df))
for i,(tr,te) in enumerate(GroupKFold(5).split(df,groups=df.scaffold),1):
    np.testing.assert_array_equal(te,np.flatnonzero(oof.fold==i))
    for col in ('scaffold','Ligand InChI Key','Ligand SMILES'):
        assert set(df.iloc[tr][col]).isdisjoint(df.iloc[te][col]), col
    refs = [fp[j] for j in tr]
    for j in te:
        similarity[j] = max(DataStructs.BulkTanimotoSimilarity(fp[j],refs))
    y = oof.actual.iloc[te]
    truth = y.rank(ascending=False,method='min') <= 33
    for name,col in [('RF G','predicted'),('GCN','gcn')]:
        p = oof[col].iloc[te]
        record = scores[(scores.fold==i)&(scores.model==name)].iloc[0]
        np.testing.assert_allclose([record.R2,record.MAE,record.RMSE],
            [r2_score(y,p),abs(p-y).mean(),np.sqrt(((p-y)**2).mean())])
        start = p.rank(ascending=False,method='min')
        end = p.rank(ascending=False,method='max')
        for k in (10,33):
            r = rank[(rank.fold==i)&(rank.model==name)&(rank.K==k)].iloc[0]
            weight = ((k-start+1)/(end-start+1)).clip(0,1)
            hits = weight[truth].sum()
            np.testing.assert_allclose([r.hits,r.recall,r.EF,r.rho],
                [hits,hits/truth.sum(),hits/k/truth.mean(),p.corr(y,method='spearman')])
rows = []
for name,col in [('RF G','predicted'),('GCN','gcn')]:
    err = oof[col]-oof.actual
    for label,idx in {'all':df.index>=0,'binding':df.assay_class=='binding',
                      'exchange':df.assay_class=='exchange','pIC50<=7':oof.actual<=7,
                      'pIC50>7':oof.actual>7,'similarity<0.5':similarity<.5,
                      'similarity>=0.5':similarity>=.5,'collision':oof.collision}.items():
        rows.append(dict(model=name,subset=label,n=idx.sum(),mae=abs(err[idx]).mean(),
                         bias=err[idx].mean(),sse_share=(err[idx]**2).sum()/(err**2).sum()))
out=pd.DataFrame(rows)
out.to_csv(root/'study/08-errors.csv',index=False)
print(out.round(4).to_string(index=False))

# Pair only matched B1 endpoints. Cross-fitted screening is still internal to one source.
cell = pd.read_csv(data/'dataset_cellular.csv')
cell['structure'] = cell['Ligand SMILES'].map(lambda s: Chem.MolToSmiles(Chem.MolFromSmiles(s)))
paired = df.assign(structure=mols.map(Chem.MolToSmiles),rf=oof.predicted,gcn=oof.gcn,
                   fold=oof.fold)
paired = paired[paired.ENTRYID_ASSAYID=='10844_2'].merge(
    cell[['structure','pIC50']], on='structure', suffixes=('_bio','_cell'),validate='one_to_one')
assert len(paired)==223
result=[]
for label,col in [('binding','pIC50_bio'),('RF G','rf'),('GCN','gcn')]:
    for fold,part in [('all',paired),*paired.groupby('fold')]:
        if len(part)<3:
            continue
        result.append(dict(model=label,fold=fold,n=len(part),
                           rho=part[col].corr(part.pIC50_cell,method='spearman'),
                           median_delta=(part[col]-part.pIC50_cell).median()))
matched=pd.DataFrame(result)
matched.to_csv(root/'study/08-cellular.csv',index=False)
print(matched.round(4).to_string(index=False))
