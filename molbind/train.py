"""Run python -m molbind.train from the repository root."""
import json
from collections import defaultdict
from hashlib import sha256

import joblib
import numpy as np
import pandas as pd
import sklearn
from rdkit import Chem, DataStructs, rdBase
from sklearn.ensemble import RandomForestRegressor

from . import BASE, MODEL, key, parse, vector


def main():
    source = MODEL.with_name('dataset_biochem.csv')
    df = pd.read_csv(source)
    mols = df['Ligand SMILES'].map(parse)
    X = np.stack(mols.map(vector))
    y = df.pIC50.to_numpy()
    structures = defaultdict(set)
    for x,m in zip(X,mols):
        structures[key(x)].add(Chem.MolToSmiles(m))
    known = set.union(*structures.values())
    assert X.shape == (1635,4102) and np.isfinite(X).all() and np.isfinite(y).all()
    assert len(known)==1634 and len(structures)==1630
    assert sum(len(s)>1 for s in structures.values()) == 4
    rf = RandomForestRegressor(n_estimators=300, max_features=.1, min_samples_leaf=1,
                               random_state=42, n_jobs=-1).fit(X,y)
    rf.n_jobs = 1
    meta = dict(rows=len(df), width=X.shape[1], structures=len(known), collision_groups=4,
                rdkit=rdBase.rdkitVersion, sklearn=sklearn.__version__,
                sha256=sha256(source.read_bytes()).hexdigest(), params=rf.get_params())
    fps = [DataStructs.BitVectToBinaryText(BASE.GetFingerprint(m)) for m in mols]
    bundle = dict(rf=rf, structures=dict(structures), known=known, fps=fps, metadata=meta,
                  examples=df['Ligand SMILES'].iloc[[0,1111,1112]].tolist())
    temp = MODEL.with_suffix('.tmp')
    joblib.dump(bundle,temp,compress=3)
    np.testing.assert_allclose(rf.predict(X),joblib.load(temp)['rf'].predict(X),rtol=0,atol=0)
    temp.replace(MODEL)
    MODEL.with_suffix('.json').write_text(json.dumps(meta,indent=2))
    print(MODEL,meta)


if __name__ == '__main__':
    main()
