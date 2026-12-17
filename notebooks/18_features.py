"""A-F feature comparison on fixed biochem scaffold holdouts."""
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


from rdkit.Chem import Descriptors, Lipinski, rdMolDescriptors

r2 = GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
r4 = GetMorganGenerator(radius=4, fpSize=2048, includeChirality=True)
plain = GetMorganGenerator(radius=4, includeChirality=False)


def stereo(m):
    # Keep environment IDs introduced by enabling chirality, in a separate channel.
    on = set(r4.GetSparseCountFingerprint(m).GetNonzeroElements())
    off = set(plain.GetSparseCountFingerprint(m).GetNonzeroElements())
    bits = np.zeros(2048, dtype=np.uint8)
    for i in on - off:
        bits[i % len(bits)] = 1
    return bits


def descriptors(m):
    return [Descriptors.MolWt(m), Descriptors.MolLogP(m), rdMolDescriptors.CalcTPSA(m),
            Lipinski.NumHDonors(m), Lipinski.NumHAcceptors(m), Lipinski.NumRotatableBonds(m)]


def main(only_f=False):
    df = pd.read_csv("data/processed/dataset_biochem.csv")
    mols = df["Ligand SMILES"].map(Chem.MolFromSmiles)
    y = df.pIC50.to_numpy()
    folds = [split(df, seed) for seed in range(5)]
    labels = mols.map(Chem.MolToSmiles)
    a = np.stack(mols.map(r2.GetFingerprintAsNumPy))
    b = np.stack(mols.map(r4.GetFingerprintAsNumPy))
    s = np.stack(mols.map(stereo))
    for i, m in enumerate(mols):
        rev = Chem.RenumberAtoms(m, list(reversed(range(m.GetNumAtoms()))))
        assert np.array_equal(s[i], stereo(rev))
        assert np.array_equal(a[i], r2.GetFingerprintAsNumPy(rev))
    props = np.stack(mols.map(descriptors))
    variants = dict(A=a, B=b, C=np.c_[a,b], D=np.c_[a,s],
                    E=np.c_[a,props], F=np.c_[a,s,props])
    print("structures", labels.nunique())
    rows = []
    for name, features in variants.items():
        if only_f and name != "F":
            continue
        X = features.astype(np.float32)
        assert np.isfinite(X).all()
        unique = len(np.unique(X, axis=0))
        if name == "F":
            assert len(set(zip(labels, map(bytes, X)))) == unique == labels.nunique()
        print(name, X.shape, unique)
        for seed, (tr, te) in enumerate(folds):
            rf = RandomForestRegressor(n_estimators=300, min_samples_leaf=2,
                                       random_state=seed, n_jobs=-1)
            rf.fit(X[tr], y[tr])
            p = rf.predict(X[te])
            rows.append(dict(model=name, seed=seed, unique=unique, width=X.shape[1],
                             train_R2=rf.score(X[tr],y[tr]), R2=r2_score(y[te],p),
                             MAE=np.mean(abs(p-y[te])), RMSE=np.sqrt(np.mean((p-y[te])**2))))
        print(pd.DataFrame(rows[-5:]).mean(numeric_only=True).round(6).to_dict())
    result = pd.DataFrame(rows)
    if only_f:
        old = pd.read_csv("study/01-features.csv")
        result = pd.concat([old, result], ignore_index=True)
    result.to_csv("study/01-features-af.csv", index=False)
    print(result.pivot(index="seed", columns="model", values="R2"))


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--only-f", action="store_true", help="Reuse existing A-E scores")
    main(parser.parse_args().only_f)
