"""Paired out-of-fold diagnostics on the same v3 rows. No model writes."""
import numpy as np
import pandas as pd
from rdkit import DataStructs
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import r2_score
from sklearn.model_selection import GroupKFold
from molbind import BASE, ROOT, parse, vector

data = ROOT/'data/processed/v3'
d = pd.read_csv(data/'dataset_biochem.csv')
d['source'] = d['Patent Number'].replace({'US20230279025':'US11453683'})
old = pd.read_csv(ROOT/'study/08-diagnostics.csv')
mols = d['Ligand SMILES'].map(parse)
fps = list(mols.map(BASE.GetFingerprint))
X = np.stack(mols.map(vector))
code = pd.factorize(pd.Series(list(map(bytes,X))))[0]
y = d.pIC50.to_numpy()
for mode in ('source','scaffold'):
    for fold,(tr,te) in enumerate(GroupKFold(5).split(X,groups=d[mode]),1):
        tr = tr[~np.isin(code[tr],code[te])]
        assert set(d[mode][tr]).isdisjoint(d[mode][te])
        model = RandomForestRegressor(n_estimators=300,max_features=.1,random_state=fold,n_jobs=-1)
        pred = model.fit(X[tr],y[tr]).predict(X[te])
        saved = old[(old.test==mode)&(old.fold==fold)].iloc[0]
        np.testing.assert_allclose([abs(pred-y[te]).mean(),r2_score(y[te],pred)],
                                   [saved.mae,saved.r2],atol=1e-9)
        refs = [fps[j] for j in tr]
        d.loc[te,mode+'_sim'] = [max(DataStructs.BulkTanimotoSimilarity(fps[j],refs)) for j in te]
        d.loc[te,mode+'_pred'] = pred
        d.loc[te,mode+'_fold'] = fold
        print(mode,fold)
    d[mode+'_error'] = d[mode+'_pred'] - y
    d[mode+'_ae'] = d[mode+'_error'].abs()
    print(mode,d[mode+'_sim'].median(),d[mode+'_ae'].mean())
assert d.filter(regex='_(pred|sim)$').notna().all().all()
d.drop(columns=['Ligand SMILES','Ligand InChI Key','scaffold']).to_csv(data/'patent_shift.csv',index_label='row')
