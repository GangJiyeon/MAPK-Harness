from pathlib import Path
import csv,json,time,hashlib,copy
import xml.etree.ElementTree as E
import numpy as np
import roadrunner as rr
P=Path(__file__).resolve().parent
def read(name):return list(csv.DictReader((P/name).open(),delimiter='\t'))
params={x['parameterId']:float(x['nominalValue']) for x in read('parameters.tsv')}
measurements=read('measurements.tsv');reference=read('simulations.tsv');conditions=read('conditions.tsv');tree=E.parse(P/'model.xml');times=sorted({float(x['time']) for x in measurements});start=time.perf_counter();cache={};dense={};checks=[]
for c in conditions:
 root=copy.deepcopy(tree.getroot());model=root.find('{*}model');global_params=model.find('{*}listOfParameters')
 for x in global_params:
  name=x.get('id')
  if name in params:x.set('value',repr(params[name]))
  if name in ['Sorafenib','UO126']:x.set('value',c[name])
 xml=E.tostring(root,encoding='unicode');r=rr.RoadRunner(xml);r.integrator.relative_tolerance=1e-10;r.integrator.absolute_tolerance=1e-12;r.integrator.maximum_num_steps=100000
 selection=['time','RAF','pRAF','MEK','pMEK','ERK','pERK'];z=np.array(r.simulate(times=times,selections=selection));cache[c['conditionId']]={t:dict(zip(selection,row)) for t,row in zip(times,z)}
 checks.append(dict(condition=c['conditionId'],nonnegative=bool(z[:,1:].min()>=-1e-10),max_conservation_error=float(max(np.max(abs(z[:,1]+z[:,2]-1)),np.max(abs(z[:,3]+z[:,4]-1)),np.max(abs(z[:,5]+z[:,6]-1))))))
 r=rr.RoadRunner(xml);r.integrator.relative_tolerance=1e-10;r.integrator.absolute_tolerance=1e-12;r.integrator.maximum_num_steps=100000
 a=np.array(r.simulate(0,10,1001,selections=selection));dense[c['conditionId']]={k:a[:,j].tolist() for j,k in enumerate(selection)}
def row_key(x):return (x['observableId'],x['simulationConditionId'],float(x['time']),x['observableParameters'])
refmap={row_key(x):x for x in reference}
assert len(refmap)==len(reference)
assert set(refmap)=={row_key(x) for x in measurements}
rows=[]
for m in measurements:
 ref=refmap[row_key(m)]
 for key in ['observableId','simulationConditionId','time','observableParameters']:
  if key=='time':assert float(m[key])==float(ref[key])
  else:assert m[key]==ref[key]
 state={'pErk':'pERK','pMek':'pMEK'}[m['observableId']];raw=cache[m['simulationConditionId']][float(m['time'])][state];scale=params[m['observableParameters']];prediction=raw*scale;noise=np.prod([params[k] for k in m['noiseParameters'].split(';')]);obs=float(m['measurement'])
 rows.append(dict(**m,prediction=prediction,reference=float(ref['simulation']),difference_to_reference=prediction-float(ref['simulation']),scale=scale,measurement_normalized=obs/scale,prediction_normalized=raw,standardized_residual=(prediction-obs)/noise))
metrics=[]
for cond in ['all',*[c['conditionId'] for c in conditions]]:
 for obs in ['pErk','pMek']:
  sub=[x for x in rows if (cond=='all' or x['simulationConditionId']==cond) and x['observableId']==obs];ys=np.array([x['measurement_normalized'] for x in sub]);yh=np.array([x['prediction_normalized'] for x in sub]);e=yh-ys
  metrics.append(dict(condition=cond,observable=obs,n=len(sub),normalized_MAE=float(abs(e).mean()),normalized_RMSE=float(np.sqrt(np.mean(e*e))),R2_normalized=float(1-np.sum(e*e)/np.sum((ys-ys.mean())**2)),standardized_residual_RMSE=float(np.sqrt(np.mean([x['standardized_residual']**2 for x in sub])))))
result=dict(model='Fiedler_BMCSystBiol2016',repository='https://github.com/PEtab-dev/petab-benchmark-problems',commit='49900951a5594a757ad5e651684c7f0a59272881',parameters='Published nominal values unchanged; no parameter optimization',conditions=conditions,n_measurements=len(rows),times_h=times,max_absolute_reference_difference=max(abs(x['difference_to_reference']) for x in rows),metrics=metrics,numerical_checks=checks,elapsed_s=time.perf_counter()-start,source_sha256={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in P.glob('*') if f.suffix in ['.xml','.tsv','.yaml']})
(P/'result.json').write_text(json.dumps(result,indent=2));(P/'curves.json').write_text(json.dumps(dense));
with (P/'comparison.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print(json.dumps(result,indent=2))
