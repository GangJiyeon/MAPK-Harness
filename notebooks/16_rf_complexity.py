"""Compare one RF constraint at a time on the five previous scaffold splits."""
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import r2_score
from molecular_features import fingerprint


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
    X = np.stack(df["Ligand SMILES"].map(fingerprint))
    y = df.pIC50.to_numpy()
    folds = [split(df, seed) for seed in range(5)]
    settings = [(depth, 1) for depth in (None, 30, 20, 10, 5)]
    settings.extend((None, leaf) for leaf in (2, 5, 10, 20))
    rows = []
    for depth, leaf in settings:
        for seed, (tr, te) in enumerate(folds):
            rf = RandomForestRegressor(n_estimators=300, random_state=seed,
                                       max_depth=depth, min_samples_leaf=leaf, n_jobs=-1)
            rf.fit(X[tr], y[tr])
            train = rf.score(X[tr], y[tr])
            test = r2_score(y[te], rf.predict(X[te]))
            rows.append(dict(max_depth=str(depth), min_samples_leaf=leaf, seed=seed,
                             train_R2=train, test_R2=test, gap=train-test,
                             mean_depth=np.mean([tree.get_depth() for tree in rf.estimators_])))
        print(depth, leaf, pd.DataFrame(rows[-5:]).mean(numeric_only=True).round(5).to_dict())
    pd.DataFrame(rows).to_csv("study/01-rf-complexity.csv", index=False)


if __name__ == "__main__":
    main()
