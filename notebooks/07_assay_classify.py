"""Rebuild reviewed labels separately from the historical RF inputs."""
from pathlib import Path
import pandas as pd
from assay_rules import REVIEW, annotate

out = Path("data/processed/v2")
out.mkdir(exist_ok=True)
df = pd.read_csv(out.parent / "g12d_with_assay.csv", dtype=str)
key = "BindingDB Reactant_set_id"
assert df[key].is_unique
annotate(df)
old = out.parent / "g12d_assay_classified.csv"
if old.exists():
    labels = pd.read_csv(old, dtype=str).set_index(key).assay_class
    assert set(labels.index) == set(df[key])
    df["previous"] = df[key].map(labels)
    audit = df.groupby(["ENTRYID_ASSAYID", "Patent Number", "previous", "assay_class",
                        "eligible"], dropna=False).size().reset_index(name="rows")
    audit["review"] = audit.ENTRYID_ASSAYID.map({k: v[1] for k,v in REVIEW.items()})
    audit.to_csv(out / "assay_audit.csv", index=False)
    print(pd.crosstab(df.previous, df.assay_class).to_string())
df.to_csv(out / "g12d_assay_classified.csv", index=False)
