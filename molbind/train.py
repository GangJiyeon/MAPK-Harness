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

from . import BASE, MODEL, ROOT, VERSION, key, parse, vector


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
    rows, unique = {'v2':(1635,1634), 'v3':(1659,1658)}[VERSION]
    assert X.shape == (rows,4102) and np.isfinite(X).all() and np.isfinite(y).all()
    assert len(known)==unique and len(structures)==unique-4
    assert sum(len(s)>1 for s in structures.values()) == 4
    fraction, leaf = .1, 1
    if VERSION == 'v3':
        outer = pd.read_csv(ROOT / 'study/08-g-outer.csv')
        assert sorted(outer.fold)==[1,2,3,4,5] and outer.n_test.sum()==rows
        counts = outer.groupby(['max_features','leaf']).size()
        # Same priority as the inner grid for equal vote counts.
        grid = [(.1,1),(.1,2),(.05,1),(.05,2)]
        fraction, leaf = max(grid,key=lambda pair: counts.get(pair,0))
    rf = RandomForestRegressor(n_estimators=300, max_features=fraction, min_samples_leaf=leaf,
                               random_state=42, n_jobs=-1).fit(X,y)
    rf.n_jobs = 1
    meta = dict(version=VERSION, rows=len(df), width=X.shape[1], structures=len(known), collision_groups=4,
                rdkit=rdBase.rdkitVersion, sklearn=sklearn.__version__,
                sha256=sha256(source.read_bytes()).hexdigest(), params=rf.get_params())
    fps = [DataStructs.BitVectToBinaryText(BASE.GetFingerprint(m)) for m in mols]
    audit = pd.read_csv(ROOT / 'study/01-stereo-audit.csv').set_index('name')
    pair = [audit.loc[f'US20240294551, Example {n}', 'smiles'] for n in (325,326)]
    assert set(pair).issubset(set(df['Ligand SMILES']))
    bundle = dict(rf=rf, structures=dict(structures), known=known, fps=fps, metadata=meta,
                  examples=[df['Ligand SMILES'].iloc[0], *pair])
    temp = MODEL.with_suffix('.tmp')
    joblib.dump(bundle,temp,compress=3)
    np.testing.assert_allclose(rf.predict(X),joblib.load(temp)['rf'].predict(X),rtol=0,atol=0)
    temp.replace(MODEL)
    MODEL.with_suffix('.json').write_text(json.dumps(meta,indent=2))
    print(MODEL,meta)


if __name__ == '__main__':
    main()
