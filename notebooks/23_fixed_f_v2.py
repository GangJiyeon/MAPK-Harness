"""Fixed F: v2 scaffold validation and matched evaluation on retained v1 rows."""
from importlib import import_module
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import r2_score

f = import_module("18_features")
root = Path("data/processed")
keys = ["Ligand InChI Key", "Ligand SMILES", "Patent Number"]


def matrix(df):
    m = df["Ligand SMILES"].map(f.Chem.MolFromSmiles)
    X = np.hstack([np.stack(m.map(fn)) for fn in
                   (f.r2.GetFingerprintAsNumPy, f.stereo, f.descriptors)]).astype(np.float32)
    assert X.shape[1] == 4102 and np.isfinite(X).all()
    labels = m.map(f.Chem.MolToSmiles)
    print(len(df), labels.nunique(), len(set(map(bytes, X))))
    assert len(set(zip(labels, map(bytes, X)))) == labels.nunique()
    for _, g in df.assign(structure=labels).groupby(pd.factorize(pd.Series(list(map(bytes, X))))[0]):
        if g.structure.nunique()>1:
            print("collision",g.index.tolist(),g.scaffold.nunique(),g["Patent Number"].unique(),g.pIC50.max()-g.pIC50.min())
    return X


def main():
    old = pd.read_csv(root / "dataset_biochem.csv")
    new = pd.read_csv(root / "v2/dataset_biochem.csv")
    x, z = matrix(old), matrix(new)
    match = old.reset_index().merge(new, on=keys, validate="one_to_one")
    assert np.allclose(match.pIC50_x, match.pIC50_y)
    assert (match.scaffold_x == match.scaffold_y).all()
    retained = set(match["index"])
    print("retained", len(retained))
    ref = pd.read_csv("study/01-f-grid.csv").query("max_features==0.1 and leaf==1").set_index("seed")
    rows = []
    def evaluate(mode, train, X, tr, test, Z, te, seed):
        assert set(train.scaffold.iloc[tr]).isdisjoint(test.scaffold.iloc[te])
        assert set(map(bytes,X[tr])).isdisjoint(map(bytes,Z[te]))
        rf = RandomForestRegressor(n_estimators=300, max_features=.1,
              min_samples_leaf=1, max_depth=None, random_state=seed, n_jobs=-1)
        rf.fit(X[tr],train.pIC50.iloc[tr])
        pred = rf.predict(Z[te])
        if mode == "matched_v1":
            assert abs(r2_score(test.pIC50.iloc[te],pred)-ref.loc[seed,"R2"]) < 1e-9
        keep = np.array([mode=="v2" or i in retained for i in te])
        target = test.pIC50.iloc[te].to_numpy()[keep]
        err = pred[keep]-target
        rows.append(dict(mode=mode,seed=seed,n_train=len(tr),n_eval=len(target),
            R2=r2_score(target,pred[keep]), MAE=np.abs(err).mean(), RMSE=np.sqrt(np.mean(err**2))))
        print(mode,seed,len(target),round(rows[-1]["R2"],5))
    for seed in range(5):
        tr, te = f.split(new,seed)
        evaluate("v2",new,z,tr,new,z,te,seed)
    for seed in range(5):
        tr, te = f.split(old,seed)
        evaluate("matched_v1",old,x,tr,old,x,te,seed)
        tr2 = np.flatnonzero(~new.scaffold.isin(old.scaffold.iloc[te]))
        evaluate("matched_v2",new,z,tr2,old,x,te,seed)
    out = pd.DataFrame(rows)
    out.to_csv("study/01-fixed-f-v2.csv",index=False)
    print(out.groupby("mode")[["R2","MAE","RMSE"]].agg(["mean","std"]))


if __name__ == "__main__":
    main()
