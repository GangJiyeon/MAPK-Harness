"""GSE228502 KPC689 exploratory QC. Run from the repository root."""
from pathlib import Path
import gzip
import numpy as np
import pandas as pd
from scipy.io import mmread

root = Path(__file__).resolve().parents[1]
raw = root / 'data/raw/GSE228502'
genes = ['Dusp6', 'Spry2', 'Spry4', 'Etv4', 'Etv5', 'Egr1', 'Fos', 'Kras', 'Mapk1', 'Mapk3']
results = []
for sample in ['GSM7122871_Cell_KPC_DMSO', 'GSM7122872_Cell_KPC_G12D']:
    def read_table(name):
        return pd.read_csv(raw / f'{sample}_{name}.tsv.gz', sep='\t', header=None)
    features = read_table('features')
    bars = read_table('barcodes')
    with gzip.open(raw / f'{sample}_matrix.mtx.gz') as handle:
        mat = mmread(handle).tocsc()
    assert mat.shape == (len(features), len(bars)) and bars[0].is_unique
    assert features[0].is_unique and mat.min() >= 0
    total = mat.sum(axis=0).A1
    detected = mat.getnnz(axis=0)
    mito = features[1].str.lower().str.startswith('mt-').to_numpy()
    assert mito.any() and total.min() > 0
    frac = mat[mito].sum(axis=0).A1 / total
    symbols = features[1].tolist()
    assert all(symbols.count(g) == 1 for g in genes)
    counts = mat[[symbols.index(g) for g in genes]].toarray().T
    qc = (detected>=500)&(frac<.2)
    for name, mask in [('all',total>0), ('qc',qc),
                       ('50k_60k',qc & (total>=50000) & (total<60000)),
                       ('60k_70k',qc & (total>=60000) & (total<70000)),
                       ('strict',(detected>=1000)&(frac<.1))]:
        row = dict(sample=sample, subset=name, cells=mask.sum(), umi=np.median(total[mask]),
                   genes=np.median(detected[mask]), mito_pct=np.median(frac[mask])*100)
        for gene, values in zip(genes,counts[mask].T):
            row[gene+'_pct'] = 100*(values>0).mean()
        panel = counts[mask,:5]
        score = np.log1p(panel*10000/total[mask,None]).mean(axis=1)
        row['panel_detected_pct'] = 100*(panel.sum(axis=1)>0).mean()
        row['panel_2plus_n'] = ((panel>0).sum(axis=1)>=2).sum()
        row['panel_2plus_pct'] = 100*((panel>0).sum(axis=1)>=2).mean()
        row['depth_rho'] = pd.Series(score).corr(pd.Series(total[mask]), method='spearman')
        row.update(zip(['p10','p50','p90'],np.quantile(score,[.1,.5,.9])))
        results.append(row)
report = pd.DataFrame(results).round(3)
report.to_csv(root/'study/18-kpc-qc.csv',index=False)
print(report.to_string(index=False))
