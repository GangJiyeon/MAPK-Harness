"""Diagnostic comparison, not independent biological validation or model calibration."""
from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

from backend.ode_model import INITIAL, rates, simulate
from molbind import ROOT

raw = ROOT/'data/raw/kras_comparison/Nature2024.xlsx'
table = pd.read_excel(raw, sheet_name='Fig 2', header=None)
assert table.iloc[193, 1] == 'ASPC1'
records = []
# The third replicate occupies later rows in the same ASPC1 block.
for row in range(195, 218):
    concentration = table.iloc[row, 1]
    if not isinstance(concentration, (float, int)) or not np.isfinite(concentration):
        continue
    for replicate in range(6):
        for well in range(2):
            column = 2+replicate*2+well
            value = table.iloc[row, column]
            if pd.notna(value):
                records.append(dict(concentration_nM=float(concentration),
                    replicate=replicate+1,well=well+1,pERK_percent=float(value),
                    excel_row=row+1,excel_column=column+1))
observed = pd.DataFrame(records)
assert len(observed) == 120
assert not observed.duplicated(['concentration_nM','replicate','well']).any()
replicate_means = observed.groupby(['concentration_nM','replicate']).pERK_percent.mean()
summary = replicate_means.groupby(level=0).agg(['mean','std','count']).reset_index()
assert (summary['count']==6).all()
# Interpolated EC50 from this same response curve. A provisional mapping input,
# never a separately measured binding IC50 or a held-out validation target.
values = summary['mean'].to_numpy()
dose = summary.concentration_nM.to_numpy()
crossing = np.flatnonzero((values[:-1]>=50)&(values[1:]<50))
assert len(crossing)==1
i = crossing[0]
log_ec50 = np.interp(50,[values[i+1],values[i]],[np.log10(dose[i+1]),np.log10(dose[i])])
ec50 = 10**log_ec50


def extended(drive, times):
    solution = solve_ivp(rates,(0,float(max(times))),INITIAL,args=(drive,),
        t_eval=np.array(times,dtype=float),method='DOP853',rtol=1e-9,atol=1e-11)
    assert solution.success and np.isfinite(solution.y).all()
    assert solution.y.min()>-1e-6
    for indices,total in [(slice(0,2),100),(slice(2,5),300),(slice(5,8),300)]:
        np.testing.assert_allclose(solution.y[indices].sum(axis=0),total,atol=1e-6,rtol=0)
    return solution.y[-1]


control_4h = extended(1,[14400])[0]
model = np.array([extended(ec50/(ec50+c),[14400])[0]/control_4h*100 for c in dose])
summary['diagnostic_model_percent'] = model
summary['assumed_effective_ic50_nM'] = ec50
summary['difference_pp'] = model-summary['mean']
observed.to_csv(ROOT/'study/24-rmc-source-values.csv',index=False)
summary.to_csv(ROOT/'study/24-rmc-dose-comparison.csv',index=False)

# Existing default reference at 2 h: same IC50 and dose yield the same drive.
# Labels have no effect on this API's ODE.
times = np.array([2,4,24,48])*3600
control = extended(1,times)
rows=[]
for c in [1,3,10,30,100]:
    drive=10/(10+c)  # 10 nM is an explicitly hypothetical common IC50.
    treated=extended(drive,times)
    for drug in ['MRTX1133','RMC-7977']:
        for t,y,b in zip(times,treated,control):
            rows.append(dict(drug=drug,dose_nM=c,hour=t/3600,
                assumed_ic50_nM=10,drive=drive,erk_pp_nM=y,
                relative_to_model_control_percent=y/b*100))
pd.DataFrame(rows).to_csv(ROOT/'study/24-two-drug-diagnostic.csv',index=False)
out = dict(source_sha256=hashlib.sha256(raw.read_bytes()).hexdigest(),
    ec50_from_same_curve_nM=float(ec50),four_hour_model_control_nM=float(control_4h),
    diagnostic_mae_percentage_points=float(abs(summary.difference_pp).mean()),
    model_times_hours=[2,4,24,48],
    limitations=['같은 곡선에서 얻은 EC50을 사용한 연결 가정 점검',
                 '측정 pERK 비율과 모형 ERK-PP 정규화 비율의 동일성 가정',
                 'Figure 4a의 두 약물 시간별 관측은 블롯 이미지로 제공',
                 '24·48시간은 기존 2시간 구현의 진단용 외삽'])
(ROOT/'study/24-comparison-summary.json').write_text(json.dumps(out,indent=2,ensure_ascii=False))
print(summary.round(3).to_string(index=False))
print(json.dumps(out,ensure_ascii=False,indent=2))

# Standalone research figure, keeping the observed normalization's negative values.
import os
import tempfile
os.environ.setdefault('MPLCONFIGDIR', str(Path(tempfile.gettempdir())/'mapk-matplotlib'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

figure, axis = plt.subplots(figsize=(8,4.7), layout='constrained')
axis.errorbar(summary.concentration_nM, summary['mean'], yerr=summary['std'],
              fmt='o-', color='#356ca6', capsize=3,
              label='RMC-7977 / AsPC-1 / 4 h, source mean ± SD')
axis.plot(summary.concentration_nM, summary.diagnostic_model_percent, 's--',
          color='#d58932', label='Current ODE mapping diagnostic')
axis.set(xscale='log', xlabel='Concentration (nM)',
         ylabel='Signal relative to respective control (%)',
         title='Experimental pERK vs uncalibrated ERK-PP mapping')
axis.axhline(100,color='#999',lw=.7)
axis.axhline(0,color='#999',lw=.7)
axis.legend(fontsize=8)
figure.text(.1,-.03,
    'Input EC50 derived from this same curve. Not an independent validation.\n'
    'Source labels Replicate 1–6; technical wells averaged before between-label SD.',fontsize=8)
figure.savefig(ROOT/'study/24-dose-comparison.png',dpi=180,bbox_inches='tight')
plt.close(figure)
