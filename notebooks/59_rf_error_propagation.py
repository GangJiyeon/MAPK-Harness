"""Paired OOF RF error propagation; no production changes or refitting."""
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from backend.ode_model import INITIAL, rates

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'study'
PROTECTED = ['backend/ode_model.py', 'backend/stochastic.py', 'backend/g12d.py',
             'molbind/cellular.py', 'data/models/g12d-cellular-series/model.joblib']
def hashes():
    return {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in PROTECTED}
def save(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False)+'\n')
def auc(drive, method="DOP853", rtol=1e-9, atol=1e-11):
    def fun(t, y):
        return [*rates(t, y[:8], drive, 1.), y[7]]
    sol = solve_ivp(fun, (0., 7200.), [*INITIAL, 0.], method=method, rtol=rtol, atol=atol)
    if not sol.success or not np.isfinite(sol.y).all() or sol.y[:8].min() < -1e-6:
        raise RuntimeError('Invalid integration')
    for a,b in [(0,2),(2,5),(5,8)]:
        assert np.max(np.abs(sol.y[a:b].sum(axis=0)-INITIAL[a:b].sum())) < 1e-6
    return float(sol.y[-1,-1])
def main():
    before = hashes()
    design = dict(protocol='random_seed_42', compounds=84, dose_nM=[10.,1000.],
                  duration_min=120, mek_scale=1., concentration_multiplier=1., hill_slope=1.,
                  output='100*(1-treated_ERKPP_AUC/untreated_ERKPP_AUC)',
                  difference='RF-input output minus measured-IC50-input output, percentage points',
                  integration='augmented ODE AUC, DOP853 rtol=1e-9 atol=1e-11',
                  scope='All 84 OOF rows, including serving-envelope rejections; stratified reporting',
                  limitation='Measured IC50 is not measured ERK AUC; assumed bridge remains unvalidated',
                  protected_hashes_before=before)
    save(ROOT/'data/harness/rf-error-propagation/design-before-run.json', design)
    data = pd.read_csv(ROOT/'data/models/g12d-cellular-series/oof_comparisons.csv')
    data = data[data.protocol.eq(design['protocol'])].copy()
    assert len(data)==84 and data.canonical.nunique()==84
    control = auc(1.)
    rows=[]
    for dose in design['dose_nM']:
        for _,r in data.iterrows():
            measured=10.**(9-float(r.pIC50_cellular))
            predicted=10.**(9-float(r.direct_cellular_rf))
            actual_drive=1/(1+dose/measured)
            rf_drive=1/(1+dose/predicted)
            comparator=100*(1-auc(actual_drive)/control)
            output=100*(1-auc(rf_drive)/control)
            rows.append(dict(canonical=r.canonical, smiles=r['Ligand SMILES'], fold=int(r.fold),
                accepted_by_training_envelope=bool(r.accepted_by_training_envelope), dose_nM=dose,
                measured_pic50=float(r.pIC50_cellular), oof_pic50=float(r.direct_cellular_rf),
                measured_ic50_nM=measured, oof_ic50_nM=predicted,
                pic50_error=float(r.direct_cellular_rf-r.pIC50_cellular),
                absolute_ic50_fold_error=max(measured/predicted,predicted/measured),
                measured_input_drive=actual_drive, rf_input_drive=rf_drive,
                measured_input_reduction_pct=comparator, rf_input_reduction_pct=output,
                difference_pp=output-comparator, absolute_difference_pp=abs(output-comparator)))
        print('Completed dose',dose,flush=True)
    result=pd.DataFrame(rows)
    result.to_csv(OUT/'48-rf-error-propagation.csv',index=False)
    stats=[]
    for dose in design['dose_nM']:
        for label,group in [('all',result[result.dose_nM.eq(dose)]),
                ('training_envelope_accepted',result[result.dose_nM.eq(dose)&result.accepted_by_training_envelope])]:
            e=group.absolute_difference_pp
            stats.append(dict(dose_nM=dose, subset=label,n=len(group), mean_absolute_pp=float(e.mean()),
                median_absolute_pp=float(e.median()), p90_absolute_pp=float(e.quantile(.9)),
                max_absolute_pp=float(e.max()), mean_signed_pp=float(group.difference_pp.mean()),
                within_5pp=int((e<=5).sum()),within_10pp=int((e<=10).sum()),
                worst=group.nlargest(3,'absolute_difference_pp').to_dict('records')))
    after=hashes()
    assert before==after
    summary=dict(design=design, control_auc_nM_s=control, paired_rows=len(result),
        rf_pic50_mae=float((data.direct_cellular_rf-data.pIC50_cellular).abs().mean()),
        median_ic50_fold_error=float(result[result.dose_nM.eq(10)].absolute_ic50_fold_error.median()),
        statistics=stats, protected_hashes_after=after,production_unchanged=True,
        default_example=result[result.canonical.eq(data.iloc[0].canonical)].to_dict('records'))
    radau_control = auc(1., 'Radau', 1e-10, 1e-12)
    checks = []
    for stat in stats:
        if stat['subset'] != 'all':
            continue
        worst = stat['worst'][0]
        comparator = 100*(1-auc(worst['measured_input_drive'], 'Radau', 1e-10, 1e-12)/radau_control)
        output = 100*(1-auc(worst['rf_input_drive'], 'Radau', 1e-10, 1e-12)/radau_control)
        checks.append(dict(dose_nM=stat['dose_nM'], radau_difference_pp=output-comparator,
            dop853_difference_pp=worst['difference_pp'],
            absolute_solver_difference_pp=abs(output-comparator-worst['difference_pp'])))
    summary['independent_solver_checks'] = checks
    summary['max_solver_difference_pp'] = max(c['absolute_solver_difference_pp'] for c in checks)
    assert summary['max_solver_difference_pp'] < 1e-4
    save(OUT/'48-rf-error-propagation-summary.json',summary)
    print(json.dumps({k:v for k,v in summary.items() if k in ['rf_pic50_mae','median_ic50_fold_error']},indent=2))
    for s in stats: print({k:v for k,v in s.items() if k!='worst'})
if __name__=='__main__': main()
