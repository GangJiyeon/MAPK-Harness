"""Run with python -m notebooks.35_v3_diagnostics. Fixed RF diagnostics only."""
from importlib import import_module
import numpy as np
import pandas as pd
from rdkit import Chem
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, r2_score, root_mean_squared_error
from sklearn.model_selection import GroupKFold

from molbind import ROOT, parse, vector
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
g = import_module('25_compare_fg')
data = ROOT/'data/processed/v3'
d = pd.read_csv(data/'dataset_biochem.csv')
m = d['Ligand SMILES'].map(parse)
canon = m.map(Chem.MolToSmiles)
X = np.stack(m.map(vector))
np.testing.assert_array_equal(X, np.hstack([np.stack(m.map(fn)) for fn in
    (g.f.r2.GetFingerprintAsNumPy, g.stereo5, g.f.descriptors)]).astype('float32'))
code = pd.factorize(pd.Series(list(map(bytes,X))))[0]
collisions = canon.groupby(code).transform('nunique') > 1
audit = pd.read_csv(ROOT/'study/01-stereo-audit.csv')
expected = audit.pair.isin(['225-226','252-253','1111-1112','1252-1253'])
assert set(d.loc[collisions,'Ligand SMILES']) == set(audit.loc[expected,'smiles'])
print('feature parity', X.shape, 'collisions', d.index[collisions].tolist())
print('duplicate',d.loc[canon.duplicated(False),['Patent Number','assay_class','pIC50']])
y = d.pIC50.to_numpy()
classes = d.assay_class.to_numpy()
patent = d['Patent Number'].replace({'US20230279025':'US11453683'})
rows = []
def fit(train,test,seed):
    rf = RandomForestRegressor(n_estimators=300,max_features=.1,random_state=seed,n_jobs=3)
    return rf.fit(X[train],y[train]).predict(X[test])

def report(name,i,te,p):
    rows.append(dict(test=name,fold=i,n=len(te),r2=r2_score(y[te],p),
                     mae=mean_absolute_error(y[te],p),rmse=root_mean_squared_error(y[te],p),
                     rho=spearmanr(y[te],p).statistic))

for mode,groups in [('scaffold',d.scaffold),('source',patent)]:
    for i,(tr,te) in enumerate(GroupKFold(5).split(X,groups=groups),1):
        if mode=='source':
            tr=tr[~np.isin(code[tr],code[te])]
        assert not set(code[tr]) & set(code[te])
        assert not set(canon.iloc[tr]) & set(canon.iloc[te])
        assert not set(groups.iloc[tr]) & set(groups.iloc[te])
        pred=fit(tr,te,i)
        report(mode,i,te,pred)
        rows[-1].update(shared_patents=len(set(patent[tr]) & set(patent[te])),
                        shared_scaffolds=len(set(d.scaffold[tr]) & set(d.scaffold[te])))
        if mode=='scaffold':
            for label in ('binding','exchange'):
                select = classes[te]==label
                report('pooled_'+label,i,te[select],pred[select])
                report('only_'+label,i,te[select],fit(tr[classes[tr]==label],te[select],i))
        print(rows[-1])
summary=pd.DataFrame(rows)
summary.to_csv(ROOT/'study/08-diagnostics.csv',index=False)
print(summary.groupby('test')[['r2','mae','rmse','rho']].mean())
