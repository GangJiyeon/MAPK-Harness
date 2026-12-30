from pathlib import Path
import csv,json,copy
import xml.etree.ElementTree as E
import numpy as np
from scipy.integrate import solve_ivp
import roadrunner as rr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent;params={x['parameterId']:float(x['nominalValue']) for x in csv.DictReader((P/'parameters.tsv').open(),delimiter='\t')};rows=list(csv.DictReader((P/'comparison.csv').open()));curves=json.loads((P/'curves.json').read_text());result=json.loads((P/'result.json').read_text());names=['RAF','pRAF','MEK','pMEK','ERK','pERK'];checks=[]
for c in result['conditions']:
 root=E.parse(P/'model.xml').getroot()
 for x in root.find('{*}model').find('{*}listOfParameters'):
  if x.get('id') in params:x.set('value',repr(params[x.get('id')]))
  if x.get('id') in ['Sorafenib','UO126']:x.set('value',c[x.get('id')])
 r=rr.RoadRunner(E.tostring(root,encoding='unicode'));initial=r.model.getFloatingSpeciesConcentrations()
 def rhs(t,y):
  a,b,d,e,f,g=y;kmax=params['k10']+params['k11']*(-np.expm1(-t/params['tau1']))*np.exp(-t/params['tau2']);v1=kmax*params['K_1']/(params['K_1']+g)*a;v2=params['k2']*b;v3=params['k3']*params['K_2']/(params['K_2']+float(c['Sorafenib']))*b*d;v4=params['k4']*e;v5=params['k5']*params['K_3']/(params['K_3']+float(c['UO126']))*e*f;v6=params['k6']*g
  return [-v1+v2,v1-v2,-v3+v4,v3-v4,-v5+v6,v5-v6]
 ts=np.array(curves[c['conditionId']]['time']);sol=solve_ivp(rhs,(0,10),initial,t_eval=ts,method='DOP853',rtol=1e-10,atol=1e-13)
 if not sol.success:raise RuntimeError(sol.message)
 ref=np.array([curves[c['conditionId']][n] for n in names]);checks.append(dict(condition=c['conditionId'],max_absolute_state_difference=float(np.max(abs(sol.y-ref))),initial_drift=float(np.max(np.abs(rhs(0,initial)))),initial_states=dict(zip(names,[float(a) for a in initial]))))
fig,axes=plt.subplots(2,3,figsize=(12,6),layout='constrained');colors=['#315aab','#d7742b','#148d77'];titles=['Control','Sorafenib 5 uM','U0126 30 uM'];peaks={o:max(curves['model1_data1'][s]) for o,s in [('pErk','pERK'),('pMek','pMEK')]}
for col,c in enumerate(result['conditions']):
 cid=c['conditionId'];curve=curves[cid]
 for ri,(o,s) in enumerate([('pMek','pMEK'),('pErk','pERK')]):
  ax=axes[ri,col];peak=peaks[o];ax.plot(curve['time'],np.array(curve[s])/peak,color=colors[col],lw=2,label='Published model; rerun')
  sub=[x for x in rows if x['observableId']==o and x['simulationConditionId']==cid];ax.scatter([float(x['time']) for x in sub],[float(x['measurement_normalized'])/peak for x in sub],s=30,color=colors[col],alpha=.75,edgecolors='white',linewidths=.4,label='Measured WB signal')
  if ri==0:ax.set_title(titles[col])
  if col==0:ax.set_ylabel(s+' relative signal\n(control model peak = 1)')
  if ri==1:ax.set_xlabel('Time after release (h)')
  ax.grid(alpha=.15);ax.set_xlim(-.15,10.2);ax.set_ylim(bottom=0)
axes[0,0].legend(fontsize=7,frameon=False);fig.suptitle('HeLa RAF-MEK-ERK: experiment vs published model, no refitting',fontsize=13);fig.savefig(P/'experiment-comparison.png',dpi=180)
# Common observation-scale normalization is from the published fitted blot scales; not new fitting.
metrics=[]
for cond in result['conditions']:
 for obs in ['pErk','pMek']:
  sub=[x for x in rows if x['observableId']==obs and x['simulationConditionId']==cond['conditionId']];err=np.array([float(x['prediction_normalized'])-float(x['measurement_normalized']) for x in sub]);metrics.append(dict(condition=cond['conditionId'],observable=obs,MAE_percent_of_model_control_peak=float(100*np.mean(abs(err))/peaks[obs]),RMSE_percent_of_model_control_peak=float(100*np.sqrt(np.mean(err*err))/peaks[obs])))
summary=dict(independent_solver_checks=checks,display_normalization='Original published blot scale first, then divide by control model peak; not a measured absolute protein fraction',control_peaks=peaks,normalized_error_metrics=metrics)
(P/'verification.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
