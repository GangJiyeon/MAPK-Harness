"""Explore radius and minimum leaf size on the same five scaffold holdouts."""
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import r2_score
from rdkit import Chem
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator


def split(df, seed):
    groups = list(df.groupby("scaffold").indices.values())
    np.random.default_rng(seed).shuffle(groups)
    train, test = [], []
    for group in groups:
        dest = train if len(train) + len(group) <= int(.8 * len(df)) else test
        dest.extend(group)
    assert len(train) + len(test) == len(df)
    assert set(df.iloc[train].scaffold).isdisjoint(df.iloc[test].scaffold)
    return train, test


def main():
    df = pd.read_csv("data/processed/dataset_biochem.csv")
    mols = df["Ligand SMILES"].map(Chem.MolFromSmiles)
    y = df.pIC50.to_numpy()
    folds = [split(df, seed) for seed in range(5)]
    rows = []
    for radius in (2, 3, 4):
        gen = GetMorganGenerator(radius=radius, fpSize=2048, includeChirality=True)
        X = np.stack(mols.map(gen.GetFingerprintAsNumPy))
        print("radius", radius, "unique", len(np.unique(X, axis=0)))
        for leaf in (1, 2, 5, 10):
            for seed, (tr, te) in enumerate(folds):
                rf = RandomForestRegressor(n_estimators=300, min_samples_leaf=leaf,
                                           random_state=seed, n_jobs=-1)
                rf.fit(X[tr], y[tr])
                train = rf.score(X[tr], y[tr])
                pred = rf.predict(X[te])
                score = r2_score(y[te], pred)
                rows.append(dict(radius=radius, leaf=leaf, seed=seed, train_R2=train,
                                 validation_R2=score, gap=train-score,
                                 MAE=np.mean(abs(y[te]-pred))))
            print(radius, leaf, pd.DataFrame(rows[-5:]).validation_R2.mean())
    results = pd.DataFrame(rows)
    results.to_csv("study/01-grid.csv", index=False)
    summary = results.groupby(["radius","leaf"]).agg(
        R2=("validation_R2","mean"), std=("validation_R2","std"),
        train=("train_R2","mean"), MAE=("MAE","mean")).sort_values("R2", ascending=False)
    print(summary.round(5))
    summary.to_csv("study/01-grid-summary.csv")


if __name__ == "__main__":
    main()
