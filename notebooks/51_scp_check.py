"""Single-cell proteomics check for population protein distributions.
Input: data/raw/scp/pr3c00212_si_002.xlsx (J Proteome Res 2023, PXD046002 supplementary file 2).
Run with python notebooks/51_scp_check.py"""
import itertools
import re
from pathlib import Path

import numpy as np
from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'data/raw/scp/pr3c00212_si_002.xlsx'
SIGNAL = {'Q02750': 'MAP2K1', 'P36507': 'MAP2K2', 'P28482': 'MAPK1'}
HOUSE = ['ACTB', 'GAPDH', 'PKM', 'ENO1', 'HSPA8', 'LDHA', 'EEF1A1', 'RPS3', 'RPL10', 'TUBB']

sheet = load_workbook(SOURCE, read_only=True, data_only=True)['Proteins']
rows = sheet.iter_rows(values_only=True)
header = list(next(rows))
cells = [i for i, h in enumerate(header)
         if isinstance(h, str) and h.startswith('Abundances (Normalized):')]


def group(index):
    text = header[index]
    return ('0813' if '0813' in text else 'ASPC1',
            'treated' if 'treated' in text else 'control',
            'FACs' if 'FACs' in text else 'Homogenate')


values = {}
for row in rows:
    gene = SIGNAL.get(row[0])
    if gene is None:
        match = re.search(r'GN=(\S+)', str(row[1]))
        gene = match.group(1) if match and match.group(1) in HOUSE else None
    if gene:
        values[gene] = np.array([row[i] if isinstance(row[i], (int, float)) else np.nan
                                 for i in cells], dtype=float)

census = {}
for i in cells:
    census[group(i)] = census.get(group(i), 0) + 1
print('cells per group')
for key in sorted(census):
    print('   ', key, census[key])

selected = [n for n, i in enumerate(cells) if group(i) == ('0813', 'control', 'FACs')]
print(f'\nPANC 0813 control FACs cells: {len(selected)}')
print('%-10s %6s %7s %7s %9s' % ('gene', 'found', 'rate', 'CV', 'log10 sd'))
kept = {}
for gene in ['MAPK1', 'MAP2K1', 'MAP2K2'] + HOUSE:
    series = values.get(gene)
    if series is None:
        print('%-10s  not identified' % gene)
        continue
    column = series[selected]
    good = column[np.isfinite(column) & (column > 0)]
    if len(good) < 10:
        print('%-10s %6d  too few' % (gene, len(good)))
        continue
    kept[gene] = column
    print('%-10s %6d %6.0f%% %7.2f %9.3f' % (gene, len(good), 100*len(good)/len(column),
          good.std(ddof=1)/good.mean(), np.std(np.log10(good), ddof=1)))

print('\npairwise correlation of log10 abundance, cells detected in both')
for a, b in itertools.combinations([g for g in ['MAPK1', 'MAP2K1', 'ACTB', 'GAPDH',
                                                'PKM', 'ENO1', 'HSPA8'] if g in kept], 2):
    x, y = kept[a], kept[b]
    both = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y > 0)
    if both.sum() >= 20:
        print('   %-8s ~ %-8s n=%3d r=%.3f'
              % (a, b, both.sum(), np.corrcoef(np.log10(x[both]), np.log10(y[both]))[0, 1]))
