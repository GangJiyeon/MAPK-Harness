"""Train a separate AGS3h pERK RF candidate; never replace the serving binding RF.
Fixed model/settings and splits; no hyperparameter or score-based series selection.
"""
import json
from hashlib import sha256
import joblib
import numpy as np
import pandas as pd
from rdkit import Chem,DataStructs
from rdkit.ML.Cluster import Butina
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import KFold,GroupKFold
from sklearn.metrics import mean_absolute_error,r2_score
from scipy.stats import spearmanr
from molbind import ROOT,BASE,parse,vector,key
from molbind.series import load_series,DIRECTORY as PARENT_DIR

OUTPUT=ROOT/'data/models/g12d-cellular-series'
PARAMS=dict(n_estimators=300,max_features=.1,min_samples_leaf=1,random_state=42,n_jobs=4)
SEEDS=[42,7,19,31,73]


def metrics(y,p):
    rho=float(spearmanr(y,p).statistic) if np.ptp(y)>0 and np.ptp(p)>0 else None
    return dict(n=len(y),r2=float(r2_score(y,p)),mae=float(mean_absolute_error(y,p)),spearman=rho)


def main():
    parent=load_series()
    bpath=ROOT/'data/processed/v4_candidate/dataset_binding.csv'
    cpath=ROOT/'data/processed/v4_candidate/dataset_cellular.csv'
    b=pd.read_csv(bpath);c=pd.read_csv(cpath)
    for d in [b,c]:d['canonical']=d['Ligand SMILES'].map(lambda s:Chem.MolToSmiles(parse(s)))
    b=b[(b['Patent Number']=='US11453683')&(b.ENTRYID_ASSAYID=='10844_2')&b.canonical.isin(parent['known'])].reset_index(drop=True)
    c=c[(c['Patent Number']=='US11453683')&(c.ENTRYID_ASSAYID=='10844_2')&(c.assay_class=='cellular')&c.canonical.isin(parent['known'])]
    p=b[['canonical','Ligand SMILES','pIC50']].merge(c[['canonical','pIC50']],on='canonical',suffixes=('_binding','_cellular')).reset_index(drop=True)
    assert len(b)==100 and len(p)==84 and p.canonical.is_unique
    Xb=np.stack(b['Ligand SMILES'].map(lambda s:vector(parse(s))))
    mols=p['Ligand SMILES'].map(parse);X=np.stack(mols.map(vector))
    keys=np.array([key(x) for x in X]);keysb=np.array([key(x) for x in Xb]);yb=b.pIC50.to_numpy();y=p.pIC50_cellular.to_numpy()
    fps=[BASE.GetFingerprint(m) for m in mols]
    distances=[]
    for i in range(1,len(fps)):distances.extend(1-v for v in DataStructs.BulkTanimotoSimilarity(fps[i],fps[:i]))
    clusters=Butina.ClusterData(distances,len(fps),.2,isDistData=True)
    groups=np.empty(len(p),int)
    for i,group in enumerate(clusters):groups[list(group)]=i
    splits=[(f'random_seed_{seed}',list(KFold(5,shuffle=True,random_state=seed).split(X))) for seed in SEEDS]
    splits.append(('neighbor_cluster_holdout',list(GroupKFold(5).split(X,groups=groups))))
    all_summary=[];fold_rows=[];oof_records=[];primary=None
    for name,folds in splits:
        predictions={m:np.full(len(p),np.nan) for m in ['direct_cellular_rf','binding_rf_train_linear','binding_rf_train_median','train_cellular_mean']}
        accepted=np.zeros(len(p),bool);nearest=np.zeros(len(p));fold_ids=np.zeros(len(p),int)
        for fold,(tr,te) in enumerate(folds,1):
            tr=tr[~np.isin(keys[tr],keys[te])]
            trb=np.where(~np.isin(keysb,keys[te]))[0]
            assert not set(keys[te])&set(keys[tr]) and not set(keys[te])&set(keysb[trb])
            if name=='neighbor_cluster_holdout':assert not set(groups[tr])&set(groups[te])
            direct=RandomForestRegressor(**PARAMS).fit(X[tr],y[tr])
            predictions['direct_cellular_rf'][te]=direct.predict(X[te])
            pred_binding=RandomForestRegressor(**PARAMS).fit(Xb[trb],yb[trb]).predict(X[te])
            slope,intercept=np.polyfit(p.pIC50_binding.iloc[tr],y[tr],1)
            offset=float(np.median(p.pIC50_binding.iloc[tr]-y[tr]))
            predictions['binding_rf_train_linear'][te]=slope*pred_binding+intercept
            predictions['binding_rf_train_median'][te]=pred_binding-offset
            predictions['train_cellular_mean'][te]=float(y[tr].mean())
            accepted[te]=np.all((X[te,-6:]>=X[tr,-6:].min(axis=0)-1e-6)&(X[te,-6:]<=X[tr,-6:].max(axis=0)+1e-6),axis=1)
            nearest[te]=[max(DataStructs.BulkTanimotoSimilarity(fps[i],[fps[j] for j in tr])) for i in te]
            fold_ids[te]=fold
            for method in predictions:
                fold_rows.append(dict(protocol=name,fold=fold,method=method,train_cellular=len(tr),train_binding=len(trb),**metrics(y[te],predictions[method][te])))
        for method,pred in predictions.items():
            assert np.isfinite(pred).all()
            all_summary.append(dict(protocol=name,method=method,**metrics(y,pred),domain_coverage=float(accepted.mean()),accepted_mae=float(mean_absolute_error(y[accepted],pred[accepted])) if accepted.any() else None))
        oof_records.append(p.assign(protocol=name,fold=fold_ids,neighbor_cluster=groups,nearest_similarity=nearest,accepted_by_training_envelope=accepted,**predictions))
        if name=='random_seed_42':primary=dict(predictions=predictions['direct_cellular_rf'],folds=fold_ids,nearest=nearest)
        print(name, json.dumps({m:metrics(y,v) for m,v in predictions.items()}),flush=True)
    frame=pd.DataFrame(all_summary)
    repeated=frame[frame.protocol.str.startswith('random_seed_')]
    aggregated={}
    for method,g in repeated.groupby('method'):
        aggregated[method]={k:dict(mean=float(g[k].mean()),minimum=float(g[k].min()),maximum=float(g[k].max())) for k in ['r2','mae','spearman','domain_coverage']}
    meta=dict(target='KRAS G12D',endpoint='cellular_pERK_IC50',cell_line='AGS',exposure_time_min=180,
        assay='10844_2',patent='US11453683',rows=84,width=4102,status='candidate_not_connected_to_ode',
        parent_model_sha256=sha256((PARENT_DIR/'model.joblib').read_bytes()).hexdigest(),
        source_sha256=dict(binding=sha256(bpath.read_bytes()).hexdigest(),cellular=sha256(cpath.read_bytes()).hexdigest()),
        selection='84 exact canonical structure pairs within the existing selected100-compound binding series. No new scaffold or target.',
        fixed_rf_params={k:v for k,v in PARAMS.items() if k!='n_jobs'},random_split_seeds=SEEDS,
        primary_evaluation=next(row for row in all_summary if row['protocol']=='random_seed_42' and row['method']=='direct_cellular_rf'),
        repeated_split_summary=aggregated,neighbor_clusters=dict(algorithm='Butina',distance_threshold=.2,similarity='chiral Morgan radius2',count=len(clusters),sizes=sorted(map(len,clusters),reverse=True)),
        limitations=['Only AGS3h reported4PL pERK IC50; no time curves, raw dose curves, slope or Emax.','Repeated CV trials overlap; min/max are split sensitivity, not independent validation or confidence intervals.','One scaffold/assay and reused exploratory data; no new-scaffold/patent/external validation.','Butina clusters are a stress test, not a guarantee that every across-cluster pair has similarity<0.8.','Direct cellular IC50 must not be substituted into the upstream ODE inhibition formula.','Domain envelope is an engineering boundary, not calibrated error confidence.'])
    rf=RandomForestRegressor(**PARAMS).fit(X,y);rf.n_jobs=1
    mapping={k:set(g.canonical) for k,g in p.assign(feature_key=keys).groupby('feature_key')}
    bundle=dict(rf=rf,scaffold=parent['scaffold'],metadata=meta,known=set(p.canonical),excluded_canonical=parent['excluded_canonical'],feature_structures=mapping,
        descriptor_min=X[:,-6:].min(axis=0),descriptor_max=X[:,-6:].max(axis=0),fps=[DataStructs.BitVectToBinaryText(fp) for fp in fps],
        oof={r.canonical:dict(prediction=float(primary['predictions'][i]),measured=float(y[i]),fold=int(primary['folds'][i]),nearest_similarity=float(primary['nearest'][i])) for i,r in p.iterrows()})
    OUTPUT.mkdir(parents=True,exist_ok=True);joblib.dump(bundle,OUTPUT/'model.joblib',compress=3)
    (OUTPUT/'metadata.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2)+'\n')
    pd.concat(oof_records,ignore_index=True).to_csv(OUTPUT/'oof_comparisons.csv',index=False)
    frame.to_csv(ROOT/'study/43-cellular-rf-scores.csv',index=False)
    pd.DataFrame(fold_rows).to_csv(ROOT/'study/43-cellular-rf-folds.csv',index=False)
    (ROOT/'study/43-cellular-rf-summary.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2)+'\n')
    print('CANDIDATE_SAVED',str(OUTPUT),flush=True)

if __name__=='__main__':main()
