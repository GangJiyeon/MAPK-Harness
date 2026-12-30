from pathlib import Path
import hashlib,json,time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.signal import find_peaks
import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from backend.ode_model import INITIAL,rates
P=Path(__file__).resolve().parent
files=['backend/ode_model.py','backend/stochastic.py','backend/g12d.py','molbind/cellular.py','data/models/g12d-cellular-series/model.joblib']
def hashes():return {n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in files}
protected=hashes();start=time.perf_counter()
design=dict(question='Does averaging different initial phases remove the non-monotonic endpoint response of the unchanged Kholodenko reference?',drives=np.linspace(0,1,41).tolist(),time_min=[175,180,185],phase_counts=[16,32],phase_distribution='Uniform over one late untreated cycle; exploratory assumption, not measured AGS phase distribution',baseline='Untreated means integrated separately for exactly the same initial states and observation times; ratio of ensemble means, not mean of ratios',single_reference='Original published initial state, not the late-cycle phase0 state',burn_in_min=480,cycle_peak_detection_after_min=360,model_change=False,rf_or_ic50_calibration=False,monotonic_tolerance=1e-5,scope='Structural/readout diagnostic, no actual drug effect, top/bottom or noise validation')
(P/'design-before-run.json').write_text(json.dumps(design,indent=2));print('Design saved',flush=True)
times=np.array(design['time_min'])*60

def run(y0,drive):
 shape=y0.shape
 def fun(t,z):return np.asarray(rates(t,z.reshape(shape),drive,1.)).ravel()
 s=solve_ivp(fun,(0,times[-1]),y0.ravel(),method='DOP853',t_eval=times,rtol=1e-9,atol=1e-11)
 if not s.success:raise RuntimeError(s.message)
 z=s.y.reshape((*shape,len(times)))
 if z.min() < -1e-7 or not np.isfinite(z).all():raise RuntimeError('state validity')
 for a,b in [(0,2),(2,5),(5,8)]:
  if not np.allclose(z[a:b].sum(axis=0),np.expand_dims(y0[a:b].sum(axis=0),-1),rtol=0,atol=1e-7):raise RuntimeError('mass balance')
 return z
burn_times=np.arange(0,480*60+1,5.)
burn=solve_ivp(rates,(0,480*60),INITIAL,args=(1.,1.),method='DOP853',t_eval=burn_times,dense_output=True,rtol=1e-10,atol=1e-12)
if not burn.success:raise RuntimeError(burn.message)
peaks,_=find_peaks(burn.y[-1]);peaks=[i for i in peaks if burn_times[i]>=360*60];assert len(peaks)>=3
left,right=burn_times[peaks[-2]],burn_times[peaks[-1]]
period=right-left;phases=left+np.arange(32)/32*period;initial=burn.sol(phases)
np.savez(P/'phase-initials.npz',states=initial,phase_times_s=phases,burn_time_s=burn_times,burn_erk_pp=burn.y[-1])
control=run(initial,1.);single_control=run(INITIAL[:,None],1.)
rows=[];all_traces={}
for i,drive in enumerate(design['drives']):
 z=run(initial,drive);one=run(INITIAL[:,None],drive)
 record=dict(drive=drive,single_ratio=(one[-1,0]/single_control[-1,0]).tolist(),ensemble16_ratio=(z[-1,::2].mean(axis=0)/control[-1,::2].mean(axis=0)).tolist(),ensemble32_ratio=(z[-1].mean(axis=0)/control[-1].mean(axis=0)).tolist())
 rows.append(record)
 if i%10==0:print('Completed',i+1,'of',len(design['drives']), 'seconds',round(time.perf_counter()-start,1),flush=True)

def diagnostics(field,j):
 vals=np.array([x[field][j] for x in rows]);delta=np.diff(vals);cross=[]
 for a,b in zip(rows[:-1],rows[1:]):
  va,vb=a[field][j]-.5,b[field][j]-.5
  if va*vb<0:cross.append([a['drive'],b['drive']])
 return dict(min_ratio=float(vals.min()),max_ratio=float(vals.max()),downward_grid_steps=int(np.sum(delta<-1e-5)),largest_downward_step=float(max(0,-delta.min())),half_response_crossing_brackets=cross,warning='Finite grid diagnostic only; no proof of continuous monotonicity or unique calibrated IC50')
summary={field:{str(t):diagnostics(field,j) for j,t in enumerate(design['time_min'])} for field in ['single_ratio','ensemble16_ratio','ensemble32_ratio']}
error=np.array([x['ensemble16_ratio'] for x in rows])-np.array([x['ensemble32_ratio'] for x in rows])
result=dict(design=design,cycle_start_s=float(left),cycle_end_s=float(right),cycle_period_min=float(period/60),late_cycle_durations_min=(np.diff(burn_times[peaks[-4:]])/60).tolist(),phase_endpoint_state_difference=float(np.max(abs(burn.sol(left)-burn.sol(right)))),diagnostics=summary,max_16_vs_32_ratio_difference=float(abs(error).max()),rows=rows,protected_before=protected,protected_after=hashes(),elapsed_s=time.perf_counter()-start)
assert result['protected_before']==result['protected_after'];(P/'result.json').write_text(json.dumps(result,indent=2));print('DONE',json.dumps({k:v for k,v in result.items() if k not in ['rows','design','protected_before','protected_after']},indent=2),flush=True)
