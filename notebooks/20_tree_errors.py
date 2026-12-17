"""Pairwise signed residual correlations on held-out scaffolds for F, leaf=1."""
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
    old = pd.read_csv("study/01-f-grid.csv").query("leaf == 1").set_index(["max_features","seed"])
    rows = []
    for fraction in (0.05, 0.10, 0.25, 0.50, 1.0):
        for seed, (tr, te) in enumerate(folds):
            rf = RandomForestRegressor(n_estimators=300, random_state=seed,
                    min_samples_leaf=1, max_features=fraction, n_jobs=-1)
            rf.fit(X[tr], y[tr])
            test = X[te]
            preds = np.stack([tree.predict(test) for tree in rf.estimators_])
            err = preds - y[te]
            pairs = np.corrcoef(err)[np.triu_indices(len(err), k=1)]
            assert len(pairs) == 44850 and np.isfinite(pairs).all()
            score = r2_score(y[te], preds.mean(axis=0))
            assert abs(score - old.loc[(fraction,seed),"R2"]) < 1e-10
            tree_mse = (err**2).mean()
            forest_mse = (err.mean(axis=0)**2).mean()
            diversity = preds.var(axis=0).mean()
            assert np.isclose(tree_mse - diversity, forest_mse)
            rows.append(dict(max_features=fraction,seed=seed,mean_r=pairs.mean(),
                tree_MSE=tree_mse,diversity=diversity,forest_MSE=forest_mse,
                mean_tree_RMSE=np.sqrt((err**2).mean(axis=1)).mean(),
                forest_RMSE=np.sqrt(forest_mse),R2=score))
        print(fraction,pd.DataFrame(rows[-5:]).mean().round(5).to_dict())
    df = pd.DataFrame(rows)
    df.to_csv("study/01-tree-errors.csv",index=False)
    df.drop(columns="seed").groupby("max_features").mean().to_csv("study/01-tree-summary.csv")
    print(df.pivot(index="seed",columns="max_features",values="mean_r"))


if __name__ == "__main__":
    main()
