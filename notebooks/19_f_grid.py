"""F model exploration. Run from repository root after 18_features.py."""
from importlib import import_module
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import r2_score

features = import_module("18_features")


def main():
    df = pd.read_csv("data/processed/dataset_biochem.csv")
    mols = df["Ligand SMILES"].map(features.Chem.MolFromSmiles)
    X = np.hstack([np.stack(mols.map(fn)) for fn in
                   (features.r2.GetFingerprintAsNumPy, features.stereo,
                    features.descriptors)]).astype(np.float32)
    labels = mols.map(features.Chem.MolToSmiles)
    assert X.shape == (652, 4102) and np.isfinite(X).all()
    assert len(set(zip(labels, map(bytes, X)))) == len(np.unique(X, axis=0)) == 651
    y = df.pIC50.to_numpy()
    folds = [features.split(df, seed) for seed in range(5)]
    old = pd.read_csv("study/01-features-af.csv").query("model=='F'").set_index("seed")
    rows = []
    for fraction in (0.05, 0.1, 0.25, 0.5, 1.0):
        for leaf in (1, 2, 5):
            for seed, (tr, te) in enumerate(folds):
                rf = RandomForestRegressor(n_estimators=300, random_state=seed,
                        min_samples_leaf=leaf, max_features=fraction, n_jobs=-1)
                rf.fit(X[tr], y[tr])
                p = rf.predict(X[te])
                score = r2_score(y[te], p)
                delta = score - old.loc[seed, "R2"]
                if fraction == 1 and leaf == 2:
                    assert abs(delta) < 1e-10
                rows.append(dict(max_features=fraction, leaf=leaf, seed=seed,
                    train=rf.score(X[tr],y[tr]), R2=score, delta=delta,
                    win=int(delta>1e-10), MAE=np.abs(p-y[te]).mean(),
                    RMSE=np.sqrt(np.mean((p-y[te])**2))))
            print(fraction,leaf,np.mean([r["R2"] for r in rows[-5:]]))
    results = pd.DataFrame(rows)
    summary = results.groupby(["max_features","leaf"]).agg(
        R2=("R2","mean"), std=("R2","std"), wins=("win","sum"), train=("train","mean"),
        MAE=("MAE","mean"), RMSE=("RMSE","mean")).sort_values("R2", ascending=False)
    results.to_csv("study/01-f-grid.csv", index=False)
    summary.to_csv("study/01-f-summary.csv")
    print(summary.round(5))


if __name__ == "__main__":
    main()
