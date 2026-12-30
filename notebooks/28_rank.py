"""Evaluate saved outer-fold predictions without refitting."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

root = Path(__file__).resolve().parents[1]
cli = argparse.ArgumentParser()
cli.add_argument('--version',choices=['v2','v3'],default='v2')
version = cli.parse_args().version
data = root / "data/processed" / version
prefix = '08' if version=='v3' else '02'
n_rows = 1659 if version=='v3' else 1635
df = pd.read_csv(data / "gcn_comparison_oof.csv")
assert len(df) == df.row.nunique() == n_rows
assert np.allclose(df.actual, pd.read_csv(data/"dataset_biochem.csv").pIC50.iloc[df.row])
assert sorted(df.groupby("fold").size()) == sorted(len(x) for x in np.array_split(np.arange(n_rows),5))
assert set(df.row)==set(range(n_rows))
assert df[["actual","predicted","gcn"]].notna().all().all()
rows = []
for fold, group in df.groupby("fold"):
    n = len(group)
    cutoff = group.actual.nlargest(33).min()
    active = group.actual >= cutoff
    for model, col in [('RF G','predicted'),('GCN','gcn')]:
        rho = spearmanr(group.actual, group[col]).statistic
        for k in (10, 33):
            threshold = group[col].nlargest(k).min()
            above = group[col] > threshold
            tied = group[col] == threshold
            hits = active[above].sum() + (k-above.sum())*active[tied].mean()
            rows.append(dict(fold=fold,model=model,K=k,cutoff=cutoff,active=active.sum(),
                             rho=rho,hits=hits,recall=hits/active.sum(),
                             EF=(hits/k)/active.mean()))
result = pd.DataFrame(rows)
result.to_csv(root/f"study/{prefix}-ranking.csv",index=False)
print(result.round(4).to_string(index=False))
print(result.groupby(['model','K'])[['rho','hits','recall','EF']].mean())
