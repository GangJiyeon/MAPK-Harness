"""G representation, inner scaffold search and outer scaffold evaluation."""
from importlib import import_module
from itertools import product
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import r2_score
from sklearn.model_selection import GroupKFold

g = import_module('25_compare_fg')
GRID = list(product((.1, .05), (1, 2)))  # ties favor the original setting


def metrics(y, p):
    return dict(R2=r2_score(y, p), MAE=np.mean(abs(y-p)), RMSE=np.sqrt(np.mean((y-p)**2)))


def main(version='v2'):
    from pathlib import Path
    root = Path(__file__).resolve().parents[1]
    data = root/'data/processed'/version
    prefix = '08' if version == 'v3' else '01'
    n, scaffolds = {'v2': (1635,583), 'v3': (1659,584)}[version]
    d = pd.read_csv(data/'dataset_biochem.csv')
    mols = d['Ligand SMILES'].map(g.f.Chem.MolFromSmiles)
    X = np.hstack([np.stack(mols.map(fn)) for fn in
                   (g.f.r2.GetFingerprintAsNumPy, g.stereo5, g.f.descriptors)]).astype(np.float32)
    y = d.pIC50.to_numpy()
    groups = d.scaffold.to_numpy()
    assert X.shape == (n,4102) and np.isfinite(X).all() and np.isfinite(y).all()
    assert d.scaffold.nunique() == scaffolds and d.scaffold.notna().all()
    codes = pd.factorize(pd.Series(list(map(bytes, X))))[0]
    structures = mols.map(g.f.Chem.MolToSmiles)
    collisions = structures.groupby(codes).transform('nunique').to_numpy() > 1
    print('structures, inputs, collision rows',structures.nunique(),len(set(codes)),collisions.sum())
    assert collisions.sum() == 8 and len(set(codes[collisions])) == 4

    def splits(ids, k):
        for a,b in GroupKFold(k).split(ids, groups=groups[ids]):
            tr,va = ids[a],ids[b]
            assert set(groups[tr]).isdisjoint(groups[va])
            assert set(codes[tr]).isdisjoint(codes[va])
            yield tr,va

    def predict(tr,te,params,seed):
        model = RandomForestRegressor(n_estimators=300, max_features=params[0],
             min_samples_leaf=params[1], random_state=seed, n_jobs=-1)
        return model.fit(X[tr],y[tr]).predict(X[te])

    oof = np.full(len(y),np.nan)
    fold = np.zeros(len(y),dtype=int)
    inner, outer = [], []
    for i,(train,test) in enumerate(splits(np.arange(len(y)),5),1):
        partitions = list(splits(train,3))
        assert np.array_equal(np.sort(np.concatenate([v for _,v in partitions])),np.sort(train))
        means = {}
        for params in GRID:
            scores = []
            for j,(tr,va) in enumerate(partitions,1):
                p = predict(tr,va,params,100*i+j)
                scores.append(r2_score(y[va],p))
                inner.append(dict(outer=i,inner=j,max_features=params[0],leaf=params[1],
                                  n_train=len(tr),n_val=len(va),R2=scores[-1]))
            means[params] = np.mean(scores)
        best = max(means,key=means.get)
        assert not fold[test].any()
        oof[test] = predict(train,test,best,i)
        fold[test] = i
        outer.append(dict(fold=i,n_train=len(train),n_test=len(test),
            scaffolds=len(set(groups[test])),max_features=best[0],leaf=best[1],
            inner_R2=means[best],**metrics(y[test],oof[test])))
        print(outer[-1])
    assert np.isfinite(oof).all() and (fold>0).all()
    for c in set(codes[collisions]):
        assert np.ptp(oof[codes==c]) < 1e-10
    results = pd.DataFrame(outer)
    print(results[['R2','MAE','RMSE']].agg(['mean','std']))
    print('pooled',metrics(y,oof),'excluding pairs (diagnostic)',metrics(y[~collisions],oof[~collisions]))
    print('pairs SSE share',np.sum((y[collisions]-oof[collisions])**2)/np.sum((y-oof)**2))
    results.to_csv(root/f'study/{prefix}-g-outer.csv',index=False)
    pd.DataFrame(inner).to_csv(root/f'study/{prefix}-g-inner.csv',index=False)
    pd.DataFrame(dict(row=d.index,fold=fold,collision=collisions,actual=y,predicted=oof)).to_csv(
        data/'g_nested_oof.csv',index=False)


if __name__=='__main__':
    import argparse
    cli = argparse.ArgumentParser()
    cli.add_argument("--version", choices=["v2","v3"], default="v2")
    main(cli.parse_args().version)
