"""Fixed RF evaluation within individual source assays, without pooling endpoints.
Run python -m notebooks.47_within_assay.
"""
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, r2_score
from sklearn.model_selection import GroupKFold, KFold
from molbind import ROOT, BASE, key, parse, vector

directory = ROOT / 'data/processed/v4_candidate'
data = pd.concat([pd.read_csv(directory / f'dataset_{name}.csv')
                  for name in ['binding', 'cellular']], ignore_index=True)
summary = data.groupby(['assay_class','Patent Number','ENTRYID_ASSAYID']).agg(
    n=('pIC50','size'), scaffolds=('scaffold','nunique'),
    pIC50_min=('pIC50','min'), pIC50_max=('pIC50','max'))
summary.to_csv(ROOT / 'study/20-assay-inventory.csv')
rows, predictions = [], []
for (endpoint, patent, assay), frame in data.groupby(['assay_class','Patent Number','ENTRYID_ASSAYID']):
    if len(frame) < 150:
        continue
    frame = frame.reset_index(drop=True)
    mols = frame['Ligand SMILES'].map(parse)
    canonical = mols.map(Chem.MolToSmiles)
    assert canonical.is_unique
    features = np.stack(mols.map(vector))
    feature_keys = np.array([key(x) for x in features])
    fps = list(mols.map(BASE.GetFingerprint))
    target = frame.pIC50.to_numpy()
    for mode in ['random', 'scaffold']:
        splitter = KFold(5,shuffle=True,random_state=42) if mode=='random' else GroupKFold(5)
        pred, baseline, similarity = [np.full(len(frame),np.nan) for _ in range(3)]
        folds = np.zeros(len(frame), dtype=int)
        for fold, (train, test) in enumerate(splitter.split(features,groups=frame.scaffold) if mode=='scaffold'
                                             else splitter.split(features),1):
            train = train[~np.isin(feature_keys[train], feature_keys[test])]
            assert not set(feature_keys[train]) & set(feature_keys[test])
            if mode=='scaffold':
                assert not set(frame.scaffold.iloc[train]) & set(frame.scaffold.iloc[test])
            rf = RandomForestRegressor(n_estimators=300,max_features=.1,min_samples_leaf=1,
                                       random_state=42,n_jobs=4).fit(features[train],target[train])
            pred[test] = rf.predict(features[test])
            baseline[test] = target[train].mean()
            folds[test] = fold
            train_fps = [fps[i] for i in train]
            similarity[test] = [max(DataStructs.BulkTanimotoSimilarity(fps[i],train_fps)) for i in test]
            rows.append(dict(endpoint=endpoint,patent=patent,assay=assay,mode=mode,fold=fold,
                n=len(test),train=len(train),r2=r2_score(target[test],pred[test]),
                mae=mean_absolute_error(target[test],pred[test]),
                baseline_mae=mean_absolute_error(target[test],baseline[test]),
                rho=spearmanr(target[test],pred[test]).statistic,
                median_similarity=np.median(similarity[test])))
        assert np.isfinite(pred).all()
        print(endpoint,patent,mode,len(frame),r2_score(target,pred),
              mean_absolute_error(target,pred),spearmanr(target,pred).statistic,flush=True)
        predictions.append(frame.assign(mode=mode,fold=folds,prediction=pred,
                                        baseline=baseline,max_similarity=similarity))
pd.DataFrame(rows).to_csv(ROOT / 'study/20-assay-folds.csv',index=False)
oof = pd.concat(predictions,ignore_index=True)
oof.to_csv(directory/'within_assay_oof.csv',index=False)
reports=[]
for (endpoint,patent,assay,mode), g in oof.groupby(['assay_class','Patent Number','ENTRYID_ASSAYID','mode']):
    reports.append(dict(endpoint=endpoint,patent=patent,assay=assay,mode=mode,n=len(g),
        r2=r2_score(g.pIC50,g.prediction),mae=mean_absolute_error(g.pIC50,g.prediction),
        baseline_mae=mean_absolute_error(g.pIC50,g.baseline),
        rho=spearmanr(g.pIC50,g.prediction).statistic,median_similarity=g.max_similarity.median()))
pd.DataFrame(reports).to_csv(ROOT / 'study/20-assay-scores.csv',index=False)
