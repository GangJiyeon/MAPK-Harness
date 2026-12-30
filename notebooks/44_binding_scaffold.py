"""Scaffold-split counterpart of 43_binding_rf. Run with python -m notebooks.44_binding_scaffold."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, r2_score
from sklearn.model_selection import GroupKFold

from molbind import ROOT, key, parse, vector

directory = ROOT / 'data/processed/v4_candidate'
source = directory / 'dataset_binding.csv'
data = pd.read_csv(source)
assert len(data) == 1188 and data.assay_class.eq('binding').all()
features = np.stack(data['Ligand SMILES'].map(parse).map(vector))
target = data.pIC50.to_numpy()
assert np.isfinite(features).all() and np.isfinite(target).all()
groups = data.scaffold.to_numpy()
assert pd.notna(groups).all()
keys = pd.Series([key(row) for row in features])
params = dict(n_estimators=300, max_features=.1, min_samples_leaf=1, random_state=42, n_jobs=4)
pred = np.full(len(data), np.nan)
baseline = pred.copy()
folds = np.zeros(len(data), dtype=int)
results = []


def scores(index):
    y = target[index]
    return dict(n=len(y), r2=r2_score(y, pred[index]), mae=mean_absolute_error(y, pred[index]),
                baseline_mae=mean_absolute_error(y, baseline[index]),
                rho=spearmanr(y, pred[index]).statistic)


for fold, (_, held) in enumerate(GroupKFold(5).split(features, groups=groups), 1):
    test = np.zeros(len(data), dtype=bool)
    test[held] = True
    train = ~test & ~keys.isin(keys[test]).to_numpy()
    assert set(groups[train]).isdisjoint(groups[test])
    model = RandomForestRegressor(**params).fit(features[train], target[train])
    pred[test] = model.predict(features[test])
    folds[test] = fold
    baseline[test] = target[train].mean()
    results.append(dict(fold=fold, train=int(train.sum()),
                        scaffolds=len(set(groups[test])), **scores(test)))
assert np.isfinite(pred).all()
report = pd.DataFrame(results)
print(report.to_string(index=False), flush=True)
print('mean', report[['r2', 'mae', 'rho']].mean().round(4).to_dict())
print('pooled', scores(np.arange(len(data))), flush=True)
report.to_csv(ROOT / 'study/14-binding-scaffold.csv', index=False)
assert (folds > 0).all()
data.assign(fold=folds, prediction=pred, train_mean=baseline).to_csv(
    directory / 'binding_scaffold_oof.csv', index=False)
