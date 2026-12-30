"""Run python -m notebooks.38_pooling. Diagnostic only, no model artifacts."""
import numpy as np
import pandas as pd
from rdkit import Chem
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import GroupKFold
from molbind import ROOT, parse, vector

folder = ROOT/'study'
d = pd.read_csv(ROOT/'data/processed/v3/dataset_biochem.csv')
d['structure'] = d['Ligand SMILES'].map(lambda s: Chem.MolToSmiles(parse(s)))
d['source'] = d['Patent Number'].replace({'US20230279025':'US11453683'})
label = d.assay_class.to_numpy()
y = d.pIC50.to_numpy()
assert len(d)==1659
print(d.groupby('assay_class').pIC50.agg(['size','mean','median','std']))
for k in ['structure','scaffold','Patent Number','source','ENTRYID_ASSAYID']:
    counts = pd.crosstab(d[k],d.assay_class)
    shared = counts[(counts>0).all(axis=1)]
    print(k, len(counts), 'shared', len(shared), 'rows', shared.sum().to_dict())
print(d.loc[d.structure.duplicated(False),['Patent Number','assay_class','pIC50']])
# Reuse the existing scaffold experiment. Verify its fold assignments by size.
prior = pd.read_csv(folder/'08-diagnostics.csv')
rows = []
def record(split,fold,kind,n,a,b):
    rows.append(dict(split=split,fold=fold,endpoint=kind,n=n,pooled_mae=a,
                     separate_mae=b,delta=a-b))

for i,(_,te) in enumerate(GroupKFold(5).split(d,groups=d.scaffold),1):
    fold = prior[prior.fold==i].set_index('test')
    for kind in ('binding','exchange'):
        a,b = fold.loc['pooled_'+kind],fold.loc['only_'+kind]
        assert a.n==b.n==sum(label[te]==kind)
        record('scaffold',i,kind,int(a.n),a.mae,b.mae)

X=np.stack(d['Ligand SMILES'].map(lambda s: vector(parse(s))))
codes=pd.factorize(pd.Series(list(map(bytes,X))))[0]

def predict(tr,te,seed):
    rf=RandomForestRegressor(n_estimators=300,max_features=.1,random_state=seed,n_jobs=-1)
    return rf.fit(X[tr],y[tr]).predict(X[te])

for i,(tr,te) in enumerate(GroupKFold(5).split(d,groups=d.source),1):
    tr=tr[~np.isin(codes[tr],codes[te])]
    assert not set(d.source[tr]) & set(d.source[te])
    assert not set(codes[tr]) & set(codes[te])
    pooled=predict(tr,te,i)
    original=prior[(prior.test=='source')&(prior.fold==i)].iloc[0]
    np.testing.assert_allclose(abs(pooled-y[te]).mean(),original.mae,atol=1e-9)
    for kind in ('binding','exchange'):
        mask=label[te]==kind
        if not mask.any():
            continue
        test=te[mask]
        only=predict(tr[label[tr]==kind],test,i)
        record('source',i,kind,len(test),abs(pooled[mask]-y[test]).mean(),
               abs(only-y[test]).mean())
    print('finished',i)

out=pd.DataFrame(rows)
out.to_csv(folder/'09-pooling.csv',index=False)
for keys,g in out.groupby(['split','endpoint']):
    print(keys, g.n.sum(), 'pooled wins',sum(g.delta<0),'/',len(g),
          np.average(g[['pooled_mae','separate_mae','delta']],weights=g.n,axis=0))
