"""Diagnose the 430-compound binding assay using the saved held-out folds."""
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor, ExtraTreesRegressor
from sklearn.metrics import mean_absolute_error, r2_score
from molbind import ROOT, BASE, key, parse, vector

directory = ROOT / 'data/processed/v4_candidate'
oof = pd.read_csv(directory / 'within_assay_oof.csv')
select = oof.assay_class.eq('binding') & oof['Patent Number'].eq('US11453683')
d = oof[select & oof['mode'].eq('scaffold')].reset_index(drop=True)
random = oof[select & oof['mode'].eq('random')].set_index('Ligand SMILES')
assert len(d)==430 and d['Ligand SMILES'].is_unique
d['random_prediction'] = d['Ligand SMILES'].map(random.prediction)
mols = d['Ligand SMILES'].map(parse)
features = np.stack(mols.map(vector))
keys = np.array([key(x) for x in features])
fps = list(mols.map(BASE.GetFingerprint))
neighbors = np.array([DataStructs.BulkTanimotoSimilarity(f, fps) for f in fps])
np.fill_diagonal(neighbors, -1)
d['error'] = d.prediction-d.pIC50
d['abs_error'] = d.error.abs()
d['random_abs_error'] = (d.random_prediction-d.pIC50).abs()
d['fold_error_ratio'] = 10**d.abs_error
d['nearest_index'] = -1
fold_rows, model_rows = [], []
alternatives = {name:np.full(len(d),np.nan) for name in ['rf_all_features','extra_trees','nearest_neighbor']}
for fold in sorted(d.fold.unique()):
    test = d.fold.eq(fold).to_numpy()
    train = ~test & ~np.isin(keys,keys[test])
    tr = np.flatnonzero(train)
    te = np.flatnonzero(test)
    nearest = tr[neighbors[np.ix_(te,tr)].argmax(axis=1)]
    d.loc[test,'nearest_index'] = nearest
    y = d.pIC50.to_numpy()
    residual = d.error.to_numpy()[test]
    variance = np.var(y[test])
    fold_rows.append(dict(fold=int(fold),n=int(test.sum()),scaffolds=d.loc[test,'scaffold'].nunique(),
        test_mean=y[test].mean(),train_mean=y[train].mean(),test_sd=y[test].std(),
        prediction_sd=d.loc[test,'prediction'].std(ddof=0),bias=residual.mean(),
        residual_variance=np.var(residual),mse=np.mean(residual**2),test_variance=variance,
        r2=r2_score(y[test],d.loc[test,'prediction']),mae=np.mean(abs(residual)),
        rho=spearmanr(y[test],d.loc[test,'prediction']).statistic,
        similarity=d.loc[test,'max_similarity'].median()))
    alternatives['nearest_neighbor'][test] = y[nearest]
    for name, model in [
        ('rf_all_features',RandomForestRegressor(n_estimators=300,max_features=1.0,random_state=42,n_jobs=4)),
        ('extra_trees',ExtraTreesRegressor(n_estimators=300,max_features=.1,random_state=42,n_jobs=4))]:
        alternatives[name][test] = model.fit(features[train],y[train]).predict(features[test])
    print('fold',fold,'finished',flush=True)
for name,prediction in [('original_rf',d.prediction.to_numpy()), *alternatives.items()]:
    for fold in [0,*sorted(d.fold.unique())]:
        use=np.ones(len(d),dtype=bool) if fold==0 else d.fold.eq(fold).to_numpy()
        model_rows.append(dict(model=name,fold=int(fold),n=int(use.sum()),
            r2=r2_score(d.pIC50[use],prediction[use]),
            mae=mean_absolute_error(d.pIC50[use],prediction[use]),
            rho=spearmanr(d.pIC50[use],prediction[use]).statistic))
    if name!='original_rf':
        d[name+'_prediction']=prediction
idx=d.nearest_index.to_numpy()
d['nearest_smiles']=d['Ligand SMILES'].iloc[idx].to_numpy()
d['nearest_pIC50']=d.pIC50.iloc[idx].to_numpy()
d['nearest_delta']=(d.pIC50-d.nearest_pIC50).abs()
d['nearest_scaffold']=d.scaffold.iloc[idx].to_numpy()
# Source trace only for retained single-measurement rows.
raw=pd.read_csv(ROOT/'data/processed/v3/g12d_assay_classified.csv',dtype=str)
raw=raw[raw.eligible.eq('True') & raw.assay_class.eq('binding') & raw['Patent Number'].eq('US11453683')]
audit = pd.read_csv(ROOT/'study/11-row-audit.csv',dtype=str)
retained = audit[(audit.endpoint=='binding') & (audit.patent=='US11453683') & (audit.decision=='keep')]
assert len(retained)==430
raw=raw[raw['BindingDB Reactant_set_id'].isin(retained.ids)]
columns=['Ligand SMILES','ENTRYID_ASSAYID']
traced=d.merge(raw[columns+['BindingDB Reactant_set_id','BindingDB Ligand Name','ic50_nM']],on=columns,validate='one_to_one')
assert len(traced)==430
traced.sort_values('abs_error',ascending=False).to_csv(ROOT/'study/21-assay-errors.csv',index=False)
pd.DataFrame(fold_rows).to_csv(ROOT/'study/21-assay-folds.csv',index=False)
pd.DataFrame(model_rows).to_csv(ROOT/'study/21-assay-models.csv',index=False)
print(pd.DataFrame(fold_rows).round(3).to_string(index=False))
print(pd.DataFrame(model_rows).query('fold==0').round(3).to_string(index=False))
print('similarity-error correlation',spearmanr(d.max_similarity,d.abs_error))
print('large errors',int((d.abs_error>=1).sum()),'random',int((d.random_abs_error>=1).sum()))
print(traced.nlargest(8,'abs_error')[['BindingDB Reactant_set_id','BindingDB Ligand Name','fold','pIC50','prediction','abs_error','max_similarity']].to_string(index=False))

# Visual comparison of the three largest errors and their held-out-fold neighbors.
from rdkit.Chem import Draw
import re

drawing_molecules, labels = [], []
for _, row in traced.nlargest(3, 'abs_error').iterrows():
    example = re.search(r'Example ([0-9]+)', row['BindingDB Ligand Name'])[1]
    drawing_molecules.extend([parse(row['Ligand SMILES']), parse(row.nearest_smiles)])
    labels.extend([
        f'Example {example} | true {row.ic50_nM:g} nM\n'
        f'RF {10**(9-row.prediction):.2f} nM | fold {row.fold}',
        f'Nearest training molecule | similarity {row.max_similarity:.3f}\n'
        f'true {10**(9-row.nearest_pIC50):.2f} nM'])
Draw.MolsToGridImage(drawing_molecules, molsPerRow=2, subImgSize=(620,360),
                    legends=labels).save(str(ROOT/'study/21-error-molecules.png'))
