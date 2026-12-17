"""Trace v2 F collisions without fitting models or changing the features."""
from importlib import import_module
from pathlib import Path
import pandas as pd
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator as fp

f = import_module("18_features")
root = Path("data/processed/v2")


def profile(m, atom):
    gen = fp.GetMorganGenerator(radius=10, includeChirality=True, includeRedundantEnvironments=True)
    info = fp.AdditionalOutput()
    info.AllocateBitInfoMap()
    gen.GetSparseCountFingerprint(m, additionalOutput=info)
    ids = {(i, r): k for k, items in info.GetBitInfoMap().items() for i,r in items}
    adjacent = [n.GetIdx() for n in m.GetAtomWithIdx(atom).GetNeighbors()]
    return next((r+1 for r in range(10) if len({ids[i,r] for i in adjacent}) == len(adjacent)), None)


def main():
    df = pd.read_csv(root/'dataset_biochem.csv')
    raw = pd.read_csv(root/'g12d_assay_classified.csv',dtype=str)
    names = raw.set_index(['ENTRYID_ASSAYID','Ligand SMILES'])['BindingDB Ligand Name'].groupby(level=[0,1]).first()
    mols = df['Ligand SMILES'].map(Chem.MolFromSmiles)
    X = np.hstack([np.stack(mols.map(fn)) for fn in
                   (f.r2.GetFingerprintAsNumPy, f.stereo, f.descriptors)]).astype(np.float32)
    rows = []
    for _, g in df.groupby(pd.factorize(pd.Series(list(map(bytes,X))))[0]):
        if mols.loc[g.index].map(Chem.MolToSmiles).nunique() == 1:
            continue
        i,j = sorted(g.index)
        a,b = mols[i],mols[j]
        assert Chem.MolToSmiles(a,False) == Chem.MolToSmiles(b,False)
        assert np.array_equal(Chem.GetAdjacencyMatrix(a), Chem.GetAdjacencyMatrix(b))
        assert [x.GetSymbol() for x in a.GetAtoms()] == [x.GetSymbol() for x in b.GetAtoms()]
        atom, = [x.GetIdx() for x,y in zip(a.GetAtoms(),b.GetAtoms()) if x.GetChiralTag()!=y.GetChiralTag()]
        first = None
        for radius in range(1,11):
            gen = fp.GetMorganGenerator(radius=radius, includeChirality=True)
            p,q = [gen.GetSparseCountFingerprint(m).GetNonzeroElements() for m in (a,b)]
            if p!=q and first is None:
                first = radius
        assert first is None or first>4
        for idx,m in [(i,a),(j,b)]:
            rec = df.loc[idx]
            center=m.GetAtomWithIdx(atom)
            rows.append(dict(pair=f"{i}-{j}",row=idx,name=names[rec.ENTRYID_ASSAYID,rec['Ligand SMILES']],
                smiles=rec['Ligand SMILES'], atom_index=atom,tag=str(center.GetChiralTag()),
                CIP=center.GetPropsAsDict().get('_CIPCode','unassigned'),
                neighbors_distinct_by=profile(m,atom),first_sparse_difference=first,
                pIC50=rec.pIC50,fold_difference=10**abs(df.pIC50[i]-df.pIC50[j])))
    result=pd.DataFrame(rows)
    print(result.drop(columns=['smiles','tag']).round(3).to_string(index=False))
    result.to_csv('study/01-stereo-audit.csv',index=False)


if __name__ == '__main__':
    main()
