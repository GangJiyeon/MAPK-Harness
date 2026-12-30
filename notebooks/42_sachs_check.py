"""Check the two stimulated T-cell cohorts only. No model fitting."""
from pathlib import Path
from hashlib import md5
from zipfile import ZipFile
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
archive = ROOT / 'data/raw/sachs/sachs.zip'
assert md5(archive.read_bytes()).hexdigest() == 'd50ccd7f88bb3705bcf6eda3978bcc41'
summary = []
with ZipFile(archive) as source:
    for name, expected in [('cd3cd28', 853), ('cd3cd28_u0126', 799)]:
        df = pd.read_csv(source.open(f'Data Files/{name}.csv'))
        assert list(df.columns) == 'Raf Mek Plcg PIP2 PIP3 Erk Akt PKA PKC P38 Jnk'.split()
        assert len(df) == expected and np.isfinite(df.to_numpy()).all()
        assert not df.duplicated().any()
        erk = df.Erk
        summary.append(dict(file=name, cells=len(df), minimum=erk.min(),
                            at_minimum=erk.eq(erk.min()).sum(), p10=erk.quantile(.1),
                            median=erk.median(), p90=erk.quantile(.9), maximum=erk.max()))
report = pd.DataFrame(summary)
report.to_csv(ROOT / 'study/12-sachs.csv', index=False)
print(report.to_string(index=False))
