"""Largest-series selection by structure/count only; fixed RF, no score-based tuning."""
import json
from hashlib import sha256
from pathlib import Path
import joblib
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import KFold
from sklearn.metrics import mean_absolute_error, r2_score
from molbind import BASE,ROOT,key,parse,vector
from molbind.series import DIRECTORY


def main():
    path=ROOT/'data/processed/v4_candidate/dataset_binding.csv'
    source=pd.read_csv(path)
    assay=source[(source['Patent Number']=='US11453683')&(source.ENTRYID_ASSAYID=='10844_2')].copy()
    chosen=assay.scaffold.value_counts().idxmax()  # Fixed by largest count before evaluating activity.
    selected=assay[assay.scaffold==chosen].copy()
    audit=pd.read_csv(ROOT/'study/22-structure-check.csv')
    excluded=set(audit.loc[audit.racemic_trans.astype(str).str.lower()=='true','smiles'].map(lambda s:Chem.MolToSmiles(parse(s))))
    selected['canonical']=selected['Ligand SMILES'].map(lambda s:Chem.MolToSmiles(parse(s)))
    excluded_rows=selected[selected.canonical.isin(excluded)].copy()
    frame=selected[~selected.canonical.isin(excluded)].reset_index(drop=True)
    mols=frame['Ligand SMILES'].map(parse)
    X=np.stack(mols.map(vector));y=frame.pIC50.to_numpy();keys=np.array([key(x) for x in X])
    assert frame.canonical.is_unique
    collision_keys={k for k,g in frame.assign(feature_key=keys).groupby('feature_key') if g.canonical.nunique()>1}
    out=np.full(len(frame),np.nan);baselines=out.copy();fold_ids=np.zeros(len(frame),int);folds=[];distances=out.copy();accepted=np.zeros(len(frame),bool)
    for fold,(tr,te) in enumerate(KFold(5,shuffle=True,random_state=42).split(X),1):
        tr=tr[~np.isin(keys[tr],keys[te])]
        model=RandomForestRegressor(n_estimators=300,max_features=.1,min_samples_leaf=1,random_state=42,n_jobs=4).fit(X[tr],y[tr])
        out[te]=model.predict(X[te]);baselines[te]=y[tr].mean();fold_ids[te]=fold
        train_fps=[BASE.GetFingerprint(mols.iloc[i]) for i in tr]
        distances[te]=[max(DataStructs.BulkTanimotoSimilarity(BASE.GetFingerprint(mols.iloc[i]),train_fps)) for i in te]
        accepted[te]=np.all((X[te,-6:]>=X[tr,-6:].min(axis=0)-1e-6)&(X[te,-6:]<=X[tr,-6:].max(axis=0)+1e-6),axis=1)
        folds.append(dict(fold=fold,n=len(te),train=len(tr),r2=r2_score(y[te],out[te]),mae=mean_absolute_error(y[te],out[te]),baseline_mae=mean_absolute_error(y[te],baselines[te])))
    evaluation=dict(protocol='5-fold shuffled within-assay, within-one-scaffold CV; identical feature vectors excluded across train/test; fixed seed42 and RF settings.',
        n=len(frame),r2=float(r2_score(y,out)),mae=float(mean_absolute_error(y,out)),baseline_mae=float(mean_absolute_error(y,baselines)),spearman=float(spearmanr(y,out).statistic),
        folds=folds,domain_test_coverage=float(accepted.mean()),
        accepted_mae=float(mean_absolute_error(y[accepted],out[accepted])) if accepted.any() else None,
        limitations=['Not scaffold-held-out or patent-held-out evaluation.','Domain filters are not calibrated per-compound confidence.','Selection and evaluation reuse previously studied data; no independent external validation.','Known samples use held-out predictions in the UI; unknown supported structures use the full-series model.','Biochemical binding IC50 is not cellular pERK IC50.','Only the confirmed racemate has been excluded; full structure/stereochemical sample audit remains incomplete.'])
    metadata=dict(target='KRAS G12D',patent='US11453683',assay='10844_2',endpoint='biochemical_binding_IC50',rows=len(frame),
        selection='Largest Murcko-scaffold group by count within the largest audited binding assay, before activity evaluation.',
        excluded_known_racemate=len(excluded_rows),source_sha256=sha256(path.read_bytes()).hexdigest(),evaluation=evaluation)
    rf=RandomForestRegressor(n_estimators=300,max_features=.1,min_samples_leaf=1,random_state=42,n_jobs=4).fit(X,y);rf.n_jobs=1
    oof={row.canonical:dict(prediction=float(out[i]),measured=float(y[i]),fold=int(fold_ids[i]),nearest_similarity=float(distances[i])) for i,row in frame.iterrows()}
    examples=[dict(label=f'검증 예시 {i+1}',smiles=frame['Ligand SMILES'].iloc[j],source='held_out_cross_validation') for i,j in enumerate([0,len(frame)//2,len(frame)-1])]
    screen=ROOT/'data/raw/g12d_structures/ligand-screen.json'
    if screen.exists():
        structures=json.loads(screen.read_text())
        mrtx=next((x for x in structures if x['pdb']=='7RPZ' and x['matches_selected_series']),None)
        if mrtx:examples.append(dict(label='MRTX1133 · 공개 구조',smiles=mrtx['smiles'],source='RCSB 7RPZ; RF estimate not a measured IC50'))
    DIRECTORY.mkdir(parents=True,exist_ok=True)
    joblib.dump(dict(rf=rf,scaffold=chosen,fps=[DataStructs.BitVectToBinaryText(BASE.GetFingerprint(m)) for m in mols],
        descriptor_min=X[:,-6:].min(axis=0),descriptor_max=X[:,-6:].max(axis=0),known=set(frame.canonical),oof=oof,
        excluded_canonical=excluded,collision_keys=collision_keys,
        feature_structures={k:set(g.canonical) for k,g in frame.assign(feature_key=keys).groupby('feature_key')},
        metadata=metadata,examples=examples),DIRECTORY/'model.joblib',compress=3)
    (DIRECTORY/'metadata.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2)+'\n')
    frame.assign(prediction=out,fold=fold_ids,baseline=baselines,nearest_similarity=distances,accepted_by_training_envelope=accepted).to_csv(DIRECTORY/'oof.csv',index=False)
    (ROOT/'study/40-g12d-series-summary.json').write_text(json.dumps(metadata,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps(metadata,ensure_ascii=False,indent=2))

if __name__=='__main__':main()
