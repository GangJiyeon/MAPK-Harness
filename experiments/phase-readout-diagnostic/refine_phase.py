from pathlib import Path
import json,time
import numpy as np
from scipy.integrate import solve_ivp
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from backend.ode_model import INITIAL,rates
P=Path(__file__).resolve().parent;first=json.loads((P/'result.json').read_text());design=dict(reason='16 vs32 phase means differed by4.26 percentage points; initial result not treated as quadrature-converged',phase_counts=[32,64,128],same_drives_and_times=True,stop_at=128,original_cycle_bounds_s=[first['cycle_start_s'],first['cycle_end_s']],scope='Refinement of observation averaging only; no drug calibration or operational model change')
(P/'refinement-before-run.json').write_text(json.dumps(design,indent=2));times=np.array(first['design']['time_min'])*60;start=time.perf_counter()
burn=solve_ivp(rates,(0,480*60),INITIAL,args=(1.,1.),method='DOP853',dense_output=True,rtol=1e-10,atol=1e-12)
assert burn.success
left,right=design['original_cycle_bounds_s'];initial=burn.sol(left+np.arange(128)/128*(right-left))
def run(drive):
 def fun(t,z):return np.asarray(rates(t,z.reshape(8,128),drive,1.)).ravel()
 s=solve_ivp(fun,(0,times[-1]),initial.ravel(),method='DOP853',t_eval=times,rtol=1e-9,atol=1e-11)
 if not s.success:raise RuntimeError(s.message)
 z=s.y.reshape(8,128,3)
 if not np.isfinite(z).all() or z.min()<-1e-7:raise RuntimeError('invalid states')
 for a,b in [(0,2),(2,5),(5,8)]:
  if not np.allclose(z[a:b].sum(axis=0),initial[a:b].sum(axis=0)[:,None],atol=1e-7,rtol=0):raise RuntimeError('mass conservation')
 return z[-1]
control=run(1.);rows=[]
for i,d in enumerate(first['design']['drives']):
 z=run(d);row=dict(drive=d)
 for n in design['phase_counts']:
  step=128//n;row[str(n)]=(z[::step].mean(axis=0)/control[::step].mean(axis=0)).tolist()
 rows.append(row)
 if i%10==0:print('refined',i+1,'of41',round(time.perf_counter()-start,1),'s',flush=True)
checks={}
for n in design['phase_counts']:
 arr=np.array([r[str(n)] for r in rows]);checks[str(n)]={}
 for j,t in enumerate(first['design']['time_min']):
  v=arr[:,j];dv=np.diff(v);checks[str(n)][str(t)]=dict(downward_grid_steps=int(np.sum(dv<-1e-5)),largest_downward_step=float(max(0,-dv.min())),half_response_crossing_brackets=[[a['drive'],b['drive']] for a,b in zip(rows[:-1],rows[1:]) if (a[str(n)][j]-.5)*(b[str(n)][j]-.5)<0])
arr=lambda n:np.array([r[str(n)] for r in rows]);result=dict(design=design,diagnostics=checks,rows=rows,max_32_vs_64_ratio_difference=float(np.max(abs(arr(32)-arr(64)))),max_64_vs_128_ratio_difference=float(np.max(abs(arr(64)-arr(128)))),elapsed_s=time.perf_counter()-start)
(P/'refinement.json').write_text(json.dumps(result,indent=2));print(json.dumps({k:v for k,v in result.items() if k not in ['rows']},indent=2),flush=True)
