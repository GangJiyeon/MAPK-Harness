"""V3 measurement-level checks against archived Google Patents HTML. No training writes."""
import argparse
import html
import re
from collections import defaultdict
from decimal import Decimal, ROUND_HALF_EVEN
from hashlib import sha256
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/'data/processed/v3'
RAW = ROOT/'data/raw/patents'
ID = 'BindingDB Reactant_set_id'
PAT = 'Patent Number'
# endpoint, unit (question mark = conditional conversion), (HTML table, id col, value col, printed table)
SPECS = {
'US10940139B2': ('range','uM',[]),
'US11453683B1': ('both','nM',[(5,1,2,'2'),(5,3,4,'2'),(8,1,2,'3'),(8,3,4,'3')]),
'US12466840B2': ('exchange','nM',[(2,0,1,'GNE')]),
'US20230279025A1': ('both','nM',[(5,1,2,'2'),(5,3,4,'2'),(8,1,2,'3'),(8,3,4,'3')]),
'US20230339981A1': ('binding','nM',[(4,0,2,'2')]),
'US20230348495A1': ('exchange','nM',[(2,1,2,'2')]),
'US20240025919A1': ('exchange','uM?',[(32,0,2,'Potencies')]),
'US20240174692A1': ('exchange','nM',[(8,1,2,'4'),(31,1,2,'11')]),
'US20240217982A1': ('exchange','uM?',[(13,0,2,'9')]),
'US20240239813A1': ('binding','nM',[(7,1,2,'3'),(7,3,4,'3')]),
'US20240294551A1': ('binding','uM',[(123,0,1,'52')]),
'US20240327425A1': ('binding','nM',[(2,1,2,'2')]),
'US20240327433A1': ('exchange','nM',[(4,1,2,'2')]),
'US20240383915A1': ('exchange','uM',[(8,0,1,'4')]),
'US20240383922A1': ('binding','nM',[(33,0,4,'4')]),
'US20240383924A1': ('exchange','nM',[(14,1,2,'4'),(33,1,2,'12')]),
'US20250042919A1': ('exchange','uM?',[(10,0,1,'5')]),
'US20250163064A1': ('binding','uM',[(21,1,2,'TR-FRET')])
}


def clean(s):
    return ' '.join(html.unescape(re.sub('<[^>]+>', '', s)).split())


def read_tables(page):
    return [[[clean(c) for c in re.findall(r'<td[^>]*>(.*?)</td>',r,re.S)]
             for r in re.findall(r'<tr[^>]*>(.*?)</tr>',t,re.S)]
            for t in re.findall(r'<table\b[^>]*class="description-table".*?</table>',page,re.S)]


def compare(value, unit, target):
    if not re.fullmatch(r'(?:\d+(?:\.\d*)?|\.\d+)',value):
        return 'not_point'
    v = Decimal(value)*(1000 if unit.startswith('uM') else 1)
    if v == target:
        return 'exact'
    digits = Decimal(1).scaleb(min(0,v.adjusted()-2))
    return 'rounded' if v.quantize(digits,rounding=ROUND_HALF_EVEN)==target else 'different'


def export_candidate(out,d):
    import math
    dest=DATA.parent/'v4_candidate'
    dest.mkdir(exist_ok=True)
    keys=['Ligand InChI Key','Ligand SMILES',PAT,'assay_class','ENTRYID_ASSAYID']
    by_id=d.merge(out,left_on=ID,right_on='id',validate='one_to_one',suffixes=('','_audit'))
    groups=by_id.groupby(keys,dropna=False).indices
    records=[]
    seen=set()
    for dataset in ['biochem','cellular']:
        frame=pd.read_csv(DATA/f'dataset_{dataset}.csv',dtype=str)
        keep=[]
        for idx,row in frame.iterrows():
            group=by_id.iloc[groups[tuple(row[keys])]]
            assert len(group)==int(row.n)
            assert not seen.intersection(group.id)
            seen.update(group.id)
            reason=set(group['status_audit'])-{'exact','rounded'}
            if group.ambiguous_id.any():
                reason.add('ambiguous_id')
            if len(group)>1:
                reason.add('multiple_records')
            if not reason:
                assert math.isclose(float(row.pIC50),9-math.log10(float(group.ic50_nM.iloc[0])),abs_tol=1e-7)
                keep.append(idx)
            records.append(dict(dataset=dataset,row_1based=idx+1,endpoint=row.assay_class,
                patent=row[PAT],ids='|'.join(group.id),decision='|'.join(sorted(reason)) or 'keep'))
        for endpoint in frame.assay_class.unique():
            subset=frame.loc[keep]
            subset=subset[subset.assay_class==endpoint]
            assert subset['Ligand SMILES'].is_unique
            subset.to_csv(dest/f'dataset_{endpoint}.csv',index=False)
    assert seen==set(out.id)
    report=pd.DataFrame(records)
    report.to_csv(ROOT/'study/11-row-audit.csv',index=False)
    print(pd.crosstab(report.decision,report.endpoint).to_string())


def run(replay=False):
    raw = pd.read_csv(DATA/'g12d_assay_classified.csv',dtype=str)
    d = raw[raw.eligible=='True']
    assert d[ID].is_unique and len(d)==1996
    assert set(d[PAT])=={k[:-2] for k in SPECS}
    if replay:
        out=pd.read_csv(ROOT/'study/11-decisions.csv',dtype={'id':str})
        assert out.id.is_unique and set(out.id)==set(d[ID])
        aligned=d.set_index(ID).loc[out.id]
        assert list(aligned.ic50_nM.astype(float))==list(out.ic50_nM)
        assert list(aligned.ENTRYID_ASSAYID)==list(out.assay)
        assert list(aligned[PAT])==list(out.patent.str[:-2])
        assert list(aligned.assay_class)==list(out.endpoint)
        export_candidate(out,d)
        return
    checks, manifest = [], []
    for patent,(endpoint,unit,cols) in SPECS.items():
        path=RAW/(patent+'.html')
        content=path.read_bytes()
        page=content.decode()
        assert patent in page
        tables=read_tables(page)
        manifest.append(dict(document=patent,sha256=sha256(content).hexdigest(),
            url=f'https://patents.google.com/patent/{patent}/en'))
        values=defaultdict(list)
        if endpoint=='range':
            for tr in re.findall(r'<tr[^>]*>(.*?)</tr>',page,re.S):
                match=re.search(r'-C(\d+)\.MOL"',tr)
                cells=re.findall(r'<td[^>]*>(.*?)</td>',tr,re.S)
                if match and len(cells)==8:
                    values['binding',match[1]].append(('7-double',clean(cells[7])))
        for t,i,j,name in cols:
            kind = ('binding' if name=='2' else 'cellular') if endpoint=='both' else endpoint
            for row in tables[t]:
                if len(row)<=j or not row[i]:
                    continue
                key=re.sub('^Compound ','',row[i]).split()[0]
                values[kind,key].append((name,row[j].replace(',','')))
        for _,row in d[d[PAT]==patent[:-2]].iterrows():
            ids = re.findall(patent[:-2]+r', (?:Example|Compound) ([^:]+)',row['BindingDB Ligand Name'])
            kind = row.assay_class
            choices=[(tag,name,v,compare(v,unit,Decimal(row.ic50_nM))) for tag in ids
                     for name,v in values[kind,tag]]
            matched=[x for x in choices if x[3] in ('exact','rounded')]
            status='review'
            if endpoint=='range':
                status='range_target_conflict'
            elif len(matched)==1 and len(values[kind,matched[0][0]])==1:
                status='unit_uncertain' if '?' in unit else matched[0][3]
            elif matched:
                status='ambiguous'
            checks.append(dict(id=row[ID],patent=patent,endpoint=kind,assay=row.ENTRYID_ASSAYID,
                       examples='|'.join(ids),ic50_nM=row.ic50_nM,unit=unit,
                       candidates='|'.join(f'{tag}:{name}:{v}' for tag,name,v,_ in choices),
                       hit=matched[0][0] if len(matched)==1 else '',status=status))
    out=pd.DataFrame(checks)
    dup=out.hit.ne('') & out.duplicated(['patent','endpoint','hit'],keep=False)
    out.loc[dup,'status']='duplicate_source'
    assert set(out.id)==set(d[ID]) and out.id.is_unique
    out['ambiguous_id']=out.examples.str.contains('[|]') | out.status.isin(['duplicate_source','ambiguous']) | out.examples.eq('')
    out.loc[out.unit.eq('uM?'),'status']='unit_uncertain'
    out.loc[out.id.isin(['1449396','1449419','1463706','1463868']),'status']='rounding_boundary'
    out.loc[out.id.isin(['1449393','1449411']),'status']='value_conflict'
    assert not out.status.eq('review').any()
    out.to_csv(ROOT/'study/11-decisions.csv',index=False)

    export_candidate(out,d)
    result=out.groupby(['patent','endpoint','status']).size().unstack(fill_value=0)
    result.to_csv(ROOT/'study/11-patent-summary.csv')
    pd.DataFrame(manifest).to_csv(ROOT/'study/11-sources.csv',index=False)
    print(result.to_string())
    print(out.status.value_counts())
    print(out.loc[out.status.isin(['review','ambiguous','duplicate_source']),
                  ['id','patent','examples','ic50_nM','candidates']].head(30).to_string(index=False))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--replay',action='store_true',help='Reuse recorded checks without rereading patents')
    run(parser.parse_args().replay)
