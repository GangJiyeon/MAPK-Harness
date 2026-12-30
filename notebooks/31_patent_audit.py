"""Audit v2 labels against patent Tables 2 and 3. No training files modified."""
import html
import re
from decimal import Decimal, ROUND_HALF_EVEN
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data/processed/v2'
SOURCES = {'10844_2': 'US11453683B1', '11445_1': 'US20230279025A1'}
GROUP = ['Ligand InChI Key', 'Ligand SMILES', 'Patent Number', 'assay_class', 'ENTRYID_ASSAYID']


def table(source, number):
    page = (ROOT / 'data/raw/patents' / (source + '.html')).read_text()
    block = page.split(f'>TABLE {number}</td>')[1].split('</table>', 1)[1]
    block = block.split('<table ', 2)[2].split('</table>', 1)[0]
    values = {}
    for tr in re.findall(r'<tr[^>]*>(.*?)</tr>', block, re.S):
        cells = [html.unescape(re.sub('<[^>]+>', '', x)).strip()
                 for x in re.findall(r'<td[^>]*>(.*?)</td>', tr, re.S)]
        if not any(cells):
            continue
        if len(cells) == 3:
            cells.extend(["", ""])
        assert len(cells) == 5, cells
        for example, value in (cells[1:3], cells[3:5]):
            if example and not example.startswith("Example"):
                if not example.isdigit():
                    print('malformed', example)
                    continue
                if example in values:
                    print('duplicate',example,values[example],value)
                    value = 'ambiguous'
                values[example] = value
    return values


def rounded(value):
    if not re.fullmatch(r'[0-9.]+', value):
        return None
    v = Decimal(value)
    return v.quantize(Decimal(1).scaleb(min(0, v.adjusted()-2)), rounding=ROUND_HALF_EVEN)


def audit():
    raw = pd.read_csv(DATA / 'g12d_assay_classified.csv', dtype=str)
    frames = []
    for assay, source in SOURCES.items():
        part = raw.loc[raw.ENTRYID_ASSAYID == assay].copy()
        part['example'] = part['BindingDB Ligand Name'].str.extract(
            source[:-2] + r', Example (\d+)(?=::|$)')
        assert part.example.notna().all()
        for number, endpoint in [(2, 'binding'), (3, 'pERK')]:
            values = table(source, number)
            print(source, number, len(values))
            part[endpoint] = part.example.map(values).fillna('')
        def match(row):
            return '+'.join(k for k in ['binding', 'pERK']
                            if rounded(row[k]) == Decimal(row.ic50_nM)) or 'unknown'
        part['match'] = part.apply(match, axis=1)
        frames.append(part)
    return pd.concat(frames)


def impact(d):
    bio = pd.read_csv(DATA / 'dataset_biochem.csv')
    raw = d[d.ENTRYID_ASSAYID == '10844_2'].copy()
    raw['label'] = 9 - np.log10(raw.ic50_nM.astype(float))
    raw['binding_only'] = raw.label.where(raw.match == 'binding')
    agg = raw.groupby(GROUP).agg(old=('label','median'), candidate=('binding_only','median'),
                                 source=('match', lambda s: '|'.join(sorted(set(s)))))
    print(agg.source.value_counts())
    joined = bio.join(agg, on=GROUP, validate='1:1')
    scope = joined.ENTRYID_ASSAYID == '10844_2'
    np.testing.assert_allclose(joined.loc[scope,'old'], bio.pIC50[scope])
    joined.loc[~scope, 'candidate'] = bio.pIC50[~scope]
    # Quarantine entire groups with ambiguous measurements.
    joined.loc[joined.source.str.contains('unknown', na=False), 'candidate'] = np.nan
    delta = (joined.candidate - joined.pIC50).abs()
    print('missing', delta.isna().sum(), 'changed', (delta > 1e-8).sum(),
          'median', delta[delta>1e-8].median(), 'max', delta.max(),
          'over 0.5', (delta>=.5).sum(), 'over 1', (delta>=1).sum())
    joined[scope][['source','pIC50','candidate']].to_csv(
        ROOT/'study/06-targets.csv', index_label='v2_row')
    return joined


if __name__ == '__main__':
    d = audit()
    print(pd.crosstab(d.ENTRYID_ASSAYID, d.match))
    d[['BindingDB Reactant_set_id','ENTRYID_ASSAYID','example','ic50_nM','match']].to_csv(
        ROOT/'study/06-measurements.csv',index=False)
    impact(d)
