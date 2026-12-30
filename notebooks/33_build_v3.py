"""Build v3 from v2 and patent tables. Run python notebooks/33_build_v3.py."""
from decimal import Decimal
from hashlib import sha256
from importlib import import_module
import json
import re

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

audit = import_module('31_patent_audit')
ROOT = audit.ROOT
OUT = audit.DATA.parent / 'v3'
ID = 'BindingDB Reactant_set_id'
SMI = 'Ligand SMILES'
ASSAY = 'ENTRYID_ASSAYID'
SOURCE = audit.DATA / 'g12d_assay_classified.csv'
PRIMARY, SECONDARY = audit.SOURCES
# Human review of the ten unresolved secondary-patent records.
HOLD = {
    '1314984': 'Example 96 mismatch; value consistent with 7',
    '1314993': 'Example 481 censored; other patent 252 matches',
    '1315007': 'Example 480 censored; other patent 259 matches',
    '1315045': 'other patent alias 278 only',
    '1315053': 'other patent alias 282 only',
    '1315225': 'other patent alias 368 only',
    '1315236': 'duplicate 140; 5161 matches older patent; already represented',
    '1315268': 'other patent alias 156 only',
    '1315369': 'duplicate 140; possible 440; identity unresolved',
    '1315407': 'Example 218: 1600 vs 1.6 nM',
}


def canonical(smiles):
    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


def review(raw):
    sub = raw[raw[ASSAY].isin(audit.SOURCES)].copy()
    sub['canonical'] = sub[SMI].map(canonical)
    seen = set()
    records = []
    for aid, patent in audit.SOURCES.items():
        tables = {label: audit.table(patent, n)
                  for label, n in [('binding', 2), ('cellular', 3)]}
        order = [(label, ex) for label, table in tables.items() for ex in table]
        for _, row in sub[sub[ASSAY] == aid].iterrows():
            rid = row[ID]
            examples = re.findall(patent[:-2] + r', Example (\d+)(?=::|$)',
                                  row['BindingDB Ligand Name'])
            hits = [(label, ex) for label, table in tables.items() for ex in examples
                    if audit.rounded(table.get(ex, '')) == Decimal(row.ic50_nM)]
            if aid == PRIMARY:
                # Additional snapshot-specific check, never used to infer a missing label.
                assert hits == [order[int(rid)-1209792]], (rid, examples, hits)
            if rid in HOLD:
                assert not hits
                status, label, ex = 'hold', '', ''
            else:
                assert len(hits) == 1, (rid, hits)
                label, ex = hits[0]
                status = 'keep'
                key = (row.canonical, label, Decimal(row.ic50_nM))
                if aid == SECONDARY and key in seen:
                    status = 'repeat'
                if aid == PRIMARY:
                    seen.add(key)
            records.append({ID:rid, ASSAY:aid, 'examples':'|'.join(examples),
                            'matched_example':ex, 'endpoint':label, 'status':status,
                            'reason':HOLD.get(rid, ''), 'ic50_nM':row.ic50_nM})
    return pd.DataFrame(records)


def build():
    raw = pd.read_csv(SOURCE, dtype=str)
    assert raw[ID].is_unique and len(raw) == 3881
    check = review(raw)
    assert set(check.loc[check.status == 'hold', ID]) == set(HOLD)
    print(pd.crosstab(check[ASSAY], [check.status, check.endpoint]))
    previous = pd.read_csv(ROOT/'study/06-measurements.csv', dtype=str)
    check = check.merge(previous[[ID,'match']], on=ID, validate='1:1', how='left')
    assert len(check) == 1119 and check.match.notna().all()
    raw['v2_class'] = raw.assay_class
    raw['v2_eligible'] = raw.eligible
    raw = raw.merge(check[[ID,'status','endpoint','matched_example']], on=ID, how='left',
                    validate='1:1')
    scope = raw.status.notna()
    raw.loc[scope,'assay_class'] = raw.endpoint.replace('', 'unresolved')
    raw['eligible'] = raw.eligible.eq('True')
    raw.loc[scope,'eligible'] = raw.status.eq('keep')
    raw['status'] = raw.status.fillna('unchanged')
    raw['pIC50'] = pd.to_numeric(raw.pIC50)
    eligible = raw[raw.eligible].copy()
    np.testing.assert_allclose(eligible.pIC50, 9-np.log10(eligible.ic50_nM.astype(float)))
    g = eligible.groupby(audit.GROUP, as_index=False).agg(pIC50=('pIC50','median'),
                                                        n=('pIC50','size'))
    assert g.n.sum() == len(eligible)
    g['scaffold'] = g[SMI].map(lambda s: MurckoScaffold.MurckoScaffoldSmiles(
        mol=Chem.MolFromSmiles(s)))
    sets = {name:g[g.assay_class == name] for name in ('binding','exchange','cellular')}
    sets['biochem'] = g[g.assay_class.isin(['binding','exchange'])]
    sets['mixed'] = g
    bio = sets['biochem']
    assert not set(raw.loc[raw.status.isin(['hold','repeat']), ID]) & set(eligible[ID])
    assert not bio.duplicated(audit.GROUP).any()
    v2 = pd.read_csv(audit.DATA/'dataset_biochem.csv')
    diff = v2.merge(bio, on=audit.GROUP, how='outer', indicator=True, validate='1:1')
    changed = (diff.pIC50_x - diff.pIC50_y).abs() > 1e-8
    assert diff.loc[changed,ASSAY].eq(PRIMARY).all()
    print(diff._merge.value_counts(), 'changed', changed.sum())
    summary = {}
    for name, frame in sets.items():
        summary[name] = dict(measurements=int(frame.n.sum()), rows=len(frame),
                             structures=int(frame[SMI].map(canonical).nunique()),
                             scaffolds=int(frame.scaffold.nunique()))
    print(summary)
    sources = [SOURCE] + [ROOT/'data/raw/patents'/f'{p}.html' for p in audit.SOURCES.values()]
    manifest = {'inputs':{f.name:sha256(f.read_bytes()).hexdigest() for f in sources},
                'datasets':summary}
    OUT.mkdir(exist_ok=True)
    raw.to_csv(OUT/'g12d_assay_classified.csv', index=False)
    check.to_csv(OUT/'patent_audit.csv', index=False)
    check[check.match == 'unknown'].to_csv(ROOT/'study/07-review.csv', index=False)
    for name, frame in sets.items():
        frame.to_csv(OUT/f'dataset_{name}.csv', index=False)
    (OUT/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')


if __name__ == '__main__':
    build()
