"""Check paired biochemical and cellular endpoints independently of model training."""
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from scipy.stats import spearmanr

root = Path(__file__).resolve().parents[1]
data = root/'data/processed/v3'
d = pd.read_csv(data/'g12d_assay_classified.csv')
d = d[d.eligible & d.status.eq('keep') & d.ENTRYID_ASSAYID.eq('10844_2')].copy()
d['structure'] = d['Ligand SMILES'].map(lambda s: Chem.MolToSmiles(Chem.MolFromSmiles(s)))
d['example'] = d.matched_example.astype(int)
results = []
for keys in [['structure'], ['structure','example']]:
    wide = d.pivot_table(index=keys,columns='assay_class',values='pIC50',aggfunc='median').dropna()
    delta = wide.binding-wide.cellular
    results.append(dict(unit='+'.join(keys),n=len(wide),rho=spearmanr(wide.binding,wide.cellular).statistic,
                        median_delta=delta.median(),median_ic50_ratio=10**delta.median(),
                        identical=(delta.abs()<1e-8).sum()))
    print(results[-1])
    if len(keys)==1:
        assert len(wide)==223
    else:
        assert wide.index.get_level_values('structure').nunique()==223
pd.DataFrame(results).to_csv(root/'study/08-pairs.csv',index=False)
