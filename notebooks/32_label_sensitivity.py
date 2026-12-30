"""Fixed RF sensitivity check, never writes the serving model."""
from importlib import import_module

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, r2_score
from sklearn.model_selection import GroupKFold

from molbind import vector, parse

audit = import_module('notebooks.31_patent_audit')
d = audit.impact(audit.audit())
X = np.stack(d['Ligand SMILES'].map(lambda s: vector(parse(s))))
mask = d.candidate.notna().to_numpy()
y = d.candidate.to_numpy()
rows = []
for i, (train, test) in enumerate(GroupKFold(5).split(X, groups=d.scaffold), 1):
    train, test = train[mask[train]], test[mask[test]]
    assert set(d.scaffold[train]).isdisjoint(d.scaffold[test])
    for label in ('pIC50', 'candidate'):
        model = RandomForestRegressor(n_estimators=300, max_features=.1,
                                      min_samples_leaf=1, random_state=i, n_jobs=-1)
        pred = model.fit(X[train], d[label].to_numpy()[train]).predict(X[test])
        rows.append(dict(fold=i,train_label=label,n=len(test),r2=r2_score(y[test],pred),
                         mae=mean_absolute_error(y[test],pred)))
out = pd.DataFrame(rows)
print(out.groupby('train_label')[['r2','mae']].mean())
out.to_csv(audit.ROOT/'study/06-sensitivity.csv',index=False)
