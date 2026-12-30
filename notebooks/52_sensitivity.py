"""One-at-a-time and simultaneous sensitivity of AUC reduction to protein-total scales.

Ruler fixed before running:
  reference  drive 0.31 (representative cellular IC50 case), all scales 1.0
  factors    mek_scale, mos_scale, erk_scale, phos_scale
  range      0.8 to 1.25 for every factor, equal width on a log scale
  output     AUC reduction = 1 - treated AUC / control AUC, control = same scales at drive 1
  ranking    OAT by absolute change, simultaneous by Spearman correlation
Run with python notebooks/52_sensitivity.py
"""
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from backend.ode_model import TIME, SCALES, simulate

ROOT = Path(__file__).resolve().parents[1]
DRIVE = 0.31
LOW, HIGH = 0.8, 1.25
SEED = 42


def reduction(**scales):
    auc = lambda d: np.trapezoid(simulate(d, **scales)[-1], TIME)
    return 1 - auc(DRIVE) / auc(1.)


base = reduction()
print(f'reference AUC reduction  {base:.4f}  (drive {DRIVE}, all scales 1.0)\n')

rows = []
for name in SCALES:
    low = reduction(**{name: LOW})
    high = reduction(**{name: HIGH})
    rows.append(dict(factor=name, at_0_80=low, at_1_25=high,
                     span=abs(high - low), direction='+' if high > low else '-'))
oat = pd.DataFrame(rows).sort_values('span', ascending=False)
print('one at a time')
print(oat.to_string(index=False, float_format=lambda v: f'{v:.4f}'))

rng = np.random.default_rng(SEED)
n = 100
draws = np.exp(rng.uniform(np.log(LOW), np.log(HIGH), size=(n, len(SCALES))))
start, values, used = time.time(), [], 0
for row in draws:
    if time.time() - start > 120:
        break
    values.append(reduction(**dict(zip(SCALES, row))))
    used += 1
values = np.array(values)
draws = draws[:used]
print(f'\nsimultaneous sampling  n={used}  reduction {values.min():.4f} to {values.max():.4f}'
      f'  sd {values.std(ddof=1):.4f}')
corr = [dict(factor=f, spearman=spearmanr(draws[:, i], values).statistic)
        for i, f in enumerate(SCALES)]
corr = pd.DataFrame(corr).assign(abs_rho=lambda d: d.spearman.abs()).sort_values(
    'abs_rho', ascending=False)
print(corr[['factor', 'spearman']].to_string(index=False, float_format=lambda v: f'{v:.3f}'))

out = oat.merge(corr[['factor', 'spearman']], on='factor')
out.insert(0, 'reference', base)
out.to_csv(ROOT / 'study/26-sensitivity.csv', index=False)
print(f'\nsaved study/26-sensitivity.csv')
