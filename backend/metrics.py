"""Aggregate saved outer-fold results, independent of the submitted molecule."""
import csv
from pathlib import Path
from statistics import mean
from molbind import VERSION

STUDY = Path(__file__).resolve().parents[1] / 'study'


def comparison():
    prefix = '08' if VERSION == 'v3' else '02'
    with (STUDY / f'{prefix}-ranking.csv').open() as file:
        ranks = list(csv.DictReader(file))
    with (STUDY / f'{prefix}-compare.csv').open() as file:
        scores = list(csv.DictReader(file))
    expected = 1659 if VERSION == 'v3' else 1635
    source_r2 = None
    if VERSION == 'v3':
        with (STUDY / '08-diagnostics.csv').open() as file:
            source_r2 = mean(float(row['r2']) for row in csv.DictReader(file)
                             if row['test'] == 'source')
    result = {}
    for k in (10, 33):
        result[k] = []
        for model in ('RF G', 'GCN'):
            rows = [r for r in ranks if r['model'] == model and int(r['K']) == k]
            folds = [r for r in scores if r['model'] == model]
            if len(rows) != 5 or len(folds) != 5 or sum(int(f['n']) for f in folds) != expected:
                raise ValueError("Incomplete evaluation for " + VERSION)
            stats = {m: mean(float(r[m]) for r in rows) for m in ('hits', 'recall', 'EF', 'rho')}
            stats.update(version=VERSION, source_r2=source_r2, total=f'{expected:,}', n_min=min(int(f['n']) for f in folds),
                         n_max=max(int(f['n']) for f in folds), active_min=min(int(r['active']) for r in rows),
                         active_max=max(int(r['active']) for r in rows))
            stats['precision'] = stats['hits'] / k
            stats.update({m: mean(float(r[m]) for r in folds) for m in ('R2','MAE','RMSE')})
            result[k].append(stats)
    return result
