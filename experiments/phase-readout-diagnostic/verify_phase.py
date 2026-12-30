from pathlib import Path
import json,numpy as np
from scipy.integrate import solve_ivp
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from backend.ode_model import INITIAL,rates
P=Path(__file__).resolve().parent;orig=json.loads((P/'result.json').read_text());ref=json.loads((P/'refinement.json').read_text());times=np.array(orig['design']['time_min'])*60
burn=solve_ivp(rates,(0,480*60),INITIAL,args=(1.,1.),method='DOP853',dense_output=True,rtol=1e-10,atol=1e-12);assert burn.success
left,right=ref['design']['original_cycle_bounds_s'];initial=burn.sol(left+np.arange(128)/128*(right-left))
def batch(drive):
 f=lambda t,z:np.asarray(rates(t,z.reshape(8,128),drive,1.)).ravel()
 s=solve_ivp(f,(0,times[-1]),initial.ravel(),method='DOP853',t_eval=times,rtol=1e-10,atol=1e-12);assert s.success
 return s.y.reshape(8,128,3)
control=batch(1.);checks=[]
for drive in [.25,.5,.75]:
 z=batch(drive);errs=[]
 for phase in [0,31,63,95]:
  s=solve_ivp(rates,(0,times[-1]),initial[:,phase],args=(drive,1.),method='Radau',t_eval=times,rtol=1e-9,atol=1e-11);assert s.success
  errs.append(float(np.max(abs(s.y-z[:,phase]))))
 stored=next(x['128'] for x in ref['rows'] if x['drive']==drive);ratio=z[-1].mean(axis=0)/control[-1].mean(axis=0)
 checks.append(dict(drive=drive,independently_verified_phases=[0,31,63,95],max_state_difference_vs_scalar_Radau=max(errs),max_ratio_difference_vs_original_batch=float(np.max(abs(ratio-stored)))))
(P/'verification.json').write_text(json.dumps(dict(scope='Selected phases and drives only; numeric consistency, not biological validation',checks=checks),indent=2));print(checks,flush=True)
