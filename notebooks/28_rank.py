"""Evaluate saved outer-fold predictions without refitting."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

root = Path(__file__).resolve().parents[1]
data = root / "data/processed/v2"
df = pd.read_csv(data / "gcn_comparison_oof.csv")
assert len(df) == df.row.nunique() == 1635
assert np.allclose(df.actual, pd.read_csv(data/"dataset_biochem.csv").pIC50.iloc[df.row])
assert df.groupby("fold").size().tolist() == [327]*5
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
result.to_csv(root/"study/02-ranking.csv",index=False)
print(result.round(4).to_string(index=False))
print(result.groupby(['model','K'])[['rho','hits','recall','EF']].mean())
