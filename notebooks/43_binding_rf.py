"""Run with python -m notebooks.43_binding_rf from the repository root."""
from hashlib import sha256

import joblib
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, r2_score

from molbind import ROOT, key, parse, vector

directory = ROOT / 'data/processed/v4_candidate'
source = directory / 'dataset_binding.csv'
data = pd.read_csv(source)
assert len(data) == 1188 and data.assay_class.eq('binding').all()
features = np.stack(data['Ligand SMILES'].map(parse).map(vector))
target = data.pIC50.to_numpy()
assert np.isfinite(features).all() and np.isfinite(target).all()
groups = data['Patent Number'].replace({'US20230279025': 'US11453683'})
keys = pd.Series([key(row) for row in features])
params = dict(n_estimators=300, max_features=.1, min_samples_leaf=1, random_state=42, n_jobs=4)
pred = np.full(len(data), np.nan)
baseline = pred.copy()
results = []


def scores(index):
    y = target[index]
    return dict(n=len(y), r2=r2_score(y, pred[index]), mae=mean_absolute_error(y, pred[index]),
                baseline_mae=mean_absolute_error(y, baseline[index]),
                rho=spearmanr(y, pred[index]).statistic)


for group in sorted(groups.unique()):
    test = groups.eq(group)
    train = ~test & ~keys.isin(keys[test])
    model = RandomForestRegressor(**params).fit(features[train], target[train])
    pred[test] = model.predict(features[test])
    baseline[test] = target[train].mean()
    results.append(dict(group=group, train=int(train.sum()), **scores(test)))
assert np.isfinite(pred).all()
report = pd.DataFrame(results)
print(report.to_string(index=False), scores(np.arange(len(data))), flush=True)
report.to_csv(ROOT / 'study/13-binding-rf.csv', index=False)
data.assign(group=groups, prediction=pred, train_mean=baseline).to_csv(directory/'binding_oof.csv', index=False)
final = RandomForestRegressor(**params).fit(features, target)
artifact = directory / 'binding_rf.joblib'
temp = artifact.with_suffix('.tmp')
joblib.dump(dict(rf=final, source_sha256=sha256(source.read_bytes()).hexdigest()), temp, compress=3)
np.testing.assert_allclose(joblib.load(temp)['rf'].predict(features), final.predict(features))
temp.replace(artifact)
