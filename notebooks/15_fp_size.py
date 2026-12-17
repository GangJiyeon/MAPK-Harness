"""Run from repository root. Compare folding collisions at fixed radius 4."""
from pathlib import Path
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import r2_score, mean_absolute_error, mean_squared_error


def split(df, seed):
    # Same scaffold allocation as 11_rf_baseline.py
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
    y = df.pIC50.to_numpy()
    mols = [Chem.MolFromSmiles(s) for s in df["Ligand SMILES"]]
    folds = [split(df, i) for i in range(5)]
    sparse = GetMorganGenerator(radius=4, includeChirality=True)
    ids = [set(sparse.GetSparseCountFingerprint(m).GetNonzeroElements()) for m in mols]
    all_ids = set().union(*ids)
    rows = []
    for size in (2048, 4096, 8192):
        gen = GetMorganGenerator(radius=4, includeChirality=True, fpSize=size)
        X = np.stack([gen.GetFingerprintAsNumPy(m) for m in mols])
        for features, x in zip(ids, X):
            assert {i % size for i in features} == set(np.flatnonzero(x))
        used = len({i % size for i in all_ids})
        loss = np.mean([len(f) - int(x.sum()) for f, x in zip(ids, X)])
        print(size, len(all_ids), used, loss)
        for seed, (tr, te) in enumerate(folds):
            rf = RandomForestRegressor(n_estimators=300, random_state=seed, n_jobs=-1)
            p = rf.fit(X[tr], y[tr]).predict(X[te])
            train_r2 = rf.score(X[tr], y[tr])
            test_r2 = r2_score(y[te], p)
            rows.append(dict(bits=size, seed=seed, identifiers=len(all_ids),
                             occupied=used, merged=len(all_ids)-used,
                             mean_merged_per_row=loss, R2=test_r2,
                             train_R2=train_r2, gap=train_r2-test_r2,
                             MAE=mean_absolute_error(y[te], p),
                             RMSE=np.sqrt(mean_squared_error(y[te], p))))
            print(seed, train_r2, test_r2, train_r2-test_r2)
    results = pd.DataFrame(rows)
    results.to_csv(Path("study/01-gap.csv"), index=False)
    print(results.groupby('bits')[['train_R2','R2','gap']].mean())


if __name__ == "__main__":
    main()
