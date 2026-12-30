"""Descriptive assay overlap, independent of prediction and ODE code."""
from pathlib import Path

import pandas as pd
from rdkit import Chem

root = Path(__file__).resolve().parents[1] / "data/processed/v2"
key = "Ligand InChI Key"


def read(name):
    table = pd.read_csv(root / f"dataset_{name}.csv").dropna(subset=[key])
    table["structure"] = table["Ligand SMILES"].map(
        lambda s: Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=True))
    return table


def main():
    bio, cell = read("biochem"), read("cellular")
    raw = pd.read_csv(root / "g12d_assay_classified.csv", dtype=str)
    raf = raw.loc[raw.ENTRYID_ASSAYID == "12946_2", key].dropna()
    print("BRAF keys, overlaps with bio and cellular:", raf.nunique(),
          len(set(raf) & set(bio[key])), len(set(raf) & set(cell[key])))
    subset = raw[raw.ENTRYID_ASSAYID.isin(["10844_2", "11445_1"])].copy()
    subset["example"] = subset["BindingDB Ligand Name"].str.extract(
        r"US20230279025, Example (\d+)(?=::|$)")
    print(subset[subset.example.isin(["1", "2"])][
        ["example", "ENTRYID_ASSAYID", "ic50_nM", "BindingDB Reactant_set_id"]])
    print("10844_2 rows and repeated groups",
          len(bio[bio.ENTRYID_ASSAYID == "10844_2"]),
          sum((bio.ENTRYID_ASSAYID == "10844_2") & (bio.n > 1)))
    for keys in [[key], ["structure"], [key, "structure"]]:
        a, b = [d.groupby(keys).pIC50.median() for d in (bio, cell)]
        pair = pd.concat([a.rename("bio"), b.rename("cell")], axis=1).dropna()
        delta = pair.cell - pair.bio
        print(keys, len(pair), "Spearman", pair.bio.corr(pair.cell, method="spearman"),
              "cell minus bio", delta.quantile([.25, .5, .75]).to_dict())
        if len(keys) == 2:
            print("same pIC50 within 1e-8", (delta.abs() < 1e-8).sum())
            for table in (bio, cell):
                matched = table.merge(pair.reset_index()[keys], on=keys)
                print(matched.groupby(["ENTRYID_ASSAYID", "Patent Number"])[key].nunique())
            print("distinct structures",pair.index.get_level_values("structure").nunique())


if __name__ == "__main__":
    main()
