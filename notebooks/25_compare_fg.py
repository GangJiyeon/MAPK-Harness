"""Fixed v2 scaffold comparison plus a dedicated holdout of the seven pair scaffolds."""
from importlib import import_module
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import r2_score

f = import_module("18_features")
on = f.GetMorganGenerator(radius=5, includeChirality=True)
off = f.GetMorganGenerator(radius=5, includeChirality=False)


def stereo5(m):
    a = set(on.GetSparseCountFingerprint(m).GetNonzeroElements())
    b = set(off.GetSparseCountFingerprint(m).GetNonzeroElements())
    bits = np.zeros(2048, dtype=np.uint8)
    for i in a-b:
        bits[i % 2048] = 1
    return bits


def main():
    d = pd.read_csv('data/processed/v2/dataset_biochem.csv')
    m = d['Ligand SMILES'].map(f.Chem.MolFromSmiles)
    y = d.pIC50.to_numpy()
    base = np.stack(m.map(f.r2.GetFingerprintAsNumPy))
    props = np.stack(m.map(f.descriptors))
    labels = m.map(f.Chem.MolToSmiles)
    audit = pd.read_csv("study/01-stereo-audit.csv")
    ids = audit.row.to_numpy()
    assert np.array_equal(d['Ligand SMILES'].iloc[ids],audit.smiles)
    keep = ~d.scaffold.isin(d.scaffold.iloc[ids])
    folds = [f.split(d,i) for i in range(5)]
    prior = pd.read_csv("study/01-fixed-f-v2.csv").query("mode=='v2'").set_index("seed")
    scores, pairs = [], []
    for name, fn in [('F',f.stereo),('G',stereo5)]:
        X = np.hstack([base,np.stack(m.map(fn)),props]).astype(np.float32)
        assert X.shape == (1635,4102) and np.isfinite(X).all()
        assert len(set(zip(labels,map(bytes,X)))) == labels.nunique()
        print(name,len(set(map(bytes,X))),"pair training",keep.sum())
        if name=='G':
            for i,mol in enumerate(m):
                rev = f.Chem.RenumberAtoms(mol,list(reversed(range(mol.GetNumAtoms()))))
                assert np.array_equal(fn(rev),X[i,2048:4096])
        for mode in ['scaffold','pairs']:
            for seed,(tr,te) in enumerate(folds):
                if mode=='pairs':
                    tr,te = np.flatnonzero(keep),ids
                assert set(d.scaffold.iloc[tr]).isdisjoint(d.scaffold.iloc[te])
                assert set(map(bytes,X[tr])).isdisjoint(map(bytes,X[te]))
                rf=RandomForestRegressor(n_estimators=300,max_features=.1,min_samples_leaf=1,
                                         random_state=seed,n_jobs=-1)
                p=rf.fit(X[tr],y[tr]).predict(X[te])
                if mode=='scaffold':
                    score=r2_score(y[te],p)
                    if name=='F':
                        assert abs(score-prior.loc[seed,'R2'])<1e-9
                    scores.append(dict(model=name,seed=seed,R2=score,MAE=np.abs(p-y[te]).mean(),
                                       RMSE=np.sqrt(np.mean((p-y[te])**2))))
                    print(name,seed,score)
                else:
                    for pair,g in audit.groupby('pair',sort=False):
                        i,j=g.row
                        a,b=p[g.index]
                        pairs.append(dict(model=name,seed=seed,pair=pair,
                            changed_bits=np.count_nonzero(X[i]!=X[j]),actual_delta=y[i]-y[j],
                            predicted_delta=a-b,MAE=(abs(a-y[i])+abs(b-y[j]))/2))
    for rows, suffix, cols in [(scores,'scores',['model']),(pairs,'pairs',['pair','model'])]:
        table=pd.DataFrame(rows)
        table.to_csv('study/01-fg-'+suffix+'.csv',index=False)
        print(table.groupby(cols).mean(numeric_only=True).round(5).to_string())


if __name__=='__main__':
    main()
