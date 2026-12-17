"""Inspect overlap in the F model and the historical random baseline."""
from importlib import import_module
import numpy as np
import pandas as pd
from sklearn.model_selection import train_test_split
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

f = import_module("18_features")


def main():
    d = pd.read_csv("data/processed/dataset_biochem.csv")
    assert not d.isna().any().any()
    m = d["Ligand SMILES"].map(Chem.MolFromSmiles)
    sc = m.map(lambda x: MurckoScaffold.MurckoScaffoldSmiles(mol=x))
    assert sc.equals(d.scaffold)
    X = np.hstack([np.stack(m.map(fn)) for fn in
                   (f.r2.GetFingerprintAsNumPy, f.stereo, f.descriptors)]).astype(np.float32)
    keys = dict(scaffold=sc, canonical=m.map(Chem.MolToSmiles),
                connectivity=d["Ligand InChI Key"].str.split("-").str[0],
                inchikey=d["Ligand InChI Key"], F=list(map(bytes,X)),
                patent=d["Patent Number"])
    print({k:len(set(v)) for k,v in keys.items()})
    rows = []
    for seed in range(5):
        for method, (tr,va) in [
            ("scaffold",f.split(d,seed)),
            ("random",train_test_split(np.arange(len(d)),test_size=.2,random_state=seed))]:
            assert sorted([*tr,*va]) == list(range(len(d)))
            row = dict(method=method,seed=seed,train=len(tr),validation=len(va))
            for k,v in keys.items():
                known = {v[i] for i in tr}
                row[k] = sum(v[i] in known for i in va)
            rows.append(row)
    result = pd.DataFrame(rows)
    print(result.to_string(index=False))
    result.to_csv("study/01-leakage.csv",index=False)


if __name__ == "__main__":
    main()
