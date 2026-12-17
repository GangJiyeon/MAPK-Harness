"""Aggregate saved outer-fold results, independent of the submitted molecule."""
import csv
from pathlib import Path
from statistics import mean

STUDY = Path(__file__).resolve().parents[1] / 'study'


def comparison():
    with (STUDY / '02-ranking.csv').open() as file:
        ranks = list(csv.DictReader(file))
    with (STUDY / '02-compare.csv').open() as file:
        scores = list(csv.DictReader(file))
    result = {}
    for k in (10, 33):
        result[k] = []
        for model in ('RF G', 'GCN'):
            rows = [r for r in ranks if r['model'] == model and int(r['K']) == k]
            folds = [r for r in scores if r['model'] == model]
            stats = {m: mean(float(r[m]) for r in rows) for m in ('hits', 'recall', 'EF', 'rho')}
            stats['precision'] = stats['hits'] / k
            stats.update({m: mean(float(r[m]) for r in folds) for m in ('R2','MAE','RMSE')})
            result[k].append(stats)
    return result
