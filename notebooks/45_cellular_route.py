"""Direct cellular RF vs binding RF + conversion, same scaffold folds, same target.
Run with python -m notebooks.45_cellular_route from the repository root."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, r2_score
from sklearn.model_selection import GroupKFold

from molbind import ROOT, key, parse, vector

D = ROOT / 'data/processed/v4_candidate'
K = 'Ligand InChI Key'
binding = pd.read_csv(D / 'dataset_binding.csv')
cellular = pd.read_csv(D / 'dataset_cellular.csv')
cell_unit = cellular.groupby(K, as_index=False).agg(
    **{'Ligand SMILES': ('Ligand SMILES', 'first'), 'Patent Number': ('Patent Number', 'first'),
       'scaffold': ('scaffold', 'first'), 'pIC50': ('pIC50', 'median')})
pairs = cell_unit.merge(binding[[K, 'Patent Number']].drop_duplicates(), on=[K, 'Patent Number'])
assert pairs[K].is_unique and len(pairs) == 210, (pairs[K].is_unique, len(pairs))

feat = {}
for frame in (binding, cellular):
    for k, s in zip(frame[K], frame['Ligand SMILES']):
        feat.setdefault(k, vector(parse(s)))
Xb = np.stack([feat[k] for k in binding[K]])
Xc = np.stack([feat[k] for k in cellular[K]])
Xp = np.stack([feat[k] for k in pairs[K]])
yb, yc = binding.pIC50.to_numpy(), cellular.pIC50.to_numpy()
yp = pairs.pIC50.to_numpy()
assert np.isfinite(Xb).all() and np.isfinite(Xc).all()

kb = pd.Series([key(v) for v in Xb])
kc = pd.Series([key(v) for v in Xc])
params = dict(n_estimators=300, max_features=.1, min_samples_leaf=1, random_state=42, n_jobs=4)
direct = np.full(len(pairs), np.nan)
routed = np.full(len(pairs), np.nan)
flat = np.full(len(pairs), np.nan)
base = np.full(len(pairs), np.nan)
rows = []

for fold, (_, held) in enumerate(GroupKFold(5).split(Xp, groups=pairs.scaffold.to_numpy()), 1):
    bad_scaffold = set(pairs.scaffold.iloc[held])
    bad_key = set(kp := [key(v) for v in Xp[held]])
    # A. direct cellular model
    tr = (~cellular.scaffold.isin(bad_scaffold) & ~kc.isin(bad_key)).to_numpy()
    direct[held] = RandomForestRegressor(**params).fit(Xc[tr], yc[tr]).predict(Xp[held])
    base[held] = yc[tr].mean()
    # B. binding model, then conversion fitted on training pairs only
    trb = (~binding.scaffold.isin(bad_scaffold) & ~kb.isin(bad_key)).to_numpy()
    model = RandomForestRegressor(**params).fit(Xb[trb], yb[trb])
    seen = ~pairs.index.isin(held)
    obs_b = binding.set_index(K).pIC50.groupby(level=0).median()
    fit = pd.DataFrame(dict(b=pairs.loc[seen, K].map(obs_b).to_numpy(), c=yp[seen])).dropna()
    offset = float(np.median(fit.b - fit.c))
    slope, intercept = np.polyfit(fit.b, fit.c, 1)
    pb = model.predict(Xp[held])
    flat[held] = pb - offset
    routed[held] = slope * pb + intercept
    rows.append(dict(fold=fold, n=len(held), n_cell_train=int(tr.sum()), n_bind_train=int(trb.sum()),
                     offset=round(offset, 3), slope=round(float(slope), 3)))

print(pd.DataFrame(rows).to_string(index=False))
print()
print('%-28s %7s %7s %8s' % ('경로', 'MAE', 'R2', 'Spearman'))
for name, p in [('A 세포 모델 직접', direct), ('B 결합 예측 + 회귀환산', routed),
                ('B\' 결합 예측 + 고정배수', flat), ('기준선 학습셋 평균', base)]:
    print('%-28s %7.3f %7.3f %8.3f' % (name, mean_absolute_error(yp, p), r2_score(yp, p),
                                       spearmanr(yp, p).statistic))
pd.DataFrame(dict(key=pairs[K], scaffold=pairs.scaffold, actual=yp, direct=direct,
                  routed=routed, flat=flat, baseline=base)).to_csv(
    ROOT / 'study/17-cellular-route.csv', index=False)
