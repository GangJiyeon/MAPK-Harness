"""Regression checks for the reviewed BindingDB 202611 snapshot."""
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem

root = Path(__file__).resolve().parents[1] / 'data/processed'
rid = 'BindingDB Reactant_set_id'
assay = 'ENTRYID_ASSAYID'
smi = 'Ligand SMILES'
key = ['Ligand InChI Key', smi, 'Patent Number', 'assay_class', assay]


def read(name, version='v3'):
    return pd.read_csv(root/version/(name+'.csv'))


old = read('g12d_assay_classified', 'v2').set_index(rid)
new = read('g12d_assay_classified').set_index(rid)
assert new.index.is_unique and new.index.equals(old.index)
pd.testing.assert_frame_equal(new[[smi, 'ic50_nM', assay]], old[[smi, 'ic50_nM', assay]])
assert new.status.value_counts().to_dict() == {
    'unchanged':2762, 'keep':704, 'hold':10, 'repeat':405}
active = new[new.eligible]
assert not active.status.isin(['hold','repeat']).any()
assert new.loc[new.status == 'unchanged','eligible'].equals(
    old.loc[new.status == 'unchanged','eligible'])
checked = active[active.status=='keep']
assert checked.matched_example.notna().all()
assert checked[checked.assay_class=='cellular'][assay].eq('10844_2').all()
assert checked[checked[assay]=='11445_1'].assay_class.eq('binding').all()
assert set(new[new.status=='hold'].index) == set(
    read('patent_audit').query("status == 'hold'")[rid])
for name, classes in [('binding',['binding']), ('exchange',['exchange']),
                      ('biochem',['binding','exchange']), ('cellular',['cellular']),
                      ('mixed',['binding','exchange','cellular'])]:
    raw = active[active.assay_class.isin(classes)]
    expected = raw.groupby(key).pIC50.median().sort_index()
    frame = read('dataset_'+name)
    assert frame.n.sum() == len(raw) and frame.scaffold.notna().all()
    pd.testing.assert_series_equal(expected,frame.set_index(key).pIC50.sort_index())
bio = read('dataset_biochem')
before = read('dataset_biochem','v2')
diff = before.merge(bio,on=key,how='outer',indicator=True,validate='1:1')
assert (diff._merge == 'right_only').sum() == 29
assert (diff._merge == 'left_only').sum() == 5
assert ((diff.pIC50_x-diff.pIC50_y).abs() > 1e-8).sum() == 223
assert len(bio)==1659 and np.isfinite(bio.pIC50).all()
canon = lambda s: Chem.MolToSmiles(Chem.MolFromSmiles(s))
a = set(bio[smi].map(canon))
b = set(read('dataset_cellular')[smi].map(canon))
assert len(a)==1658 and len(b)==228 and len(a & b)==223
print('v3 checks passed: 3881 measurements retained, 1659 biochemical rows, 223 shared structures')
