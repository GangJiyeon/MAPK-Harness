"""Exploratory cellular-potency bridge; production RF/ODE/SSA left unchanged.

Run from repository root: .venv/bin/python -m notebooks.58_bridge_sensitivity
The design is written before simulations. Ranges are not biological estimates.
"""
import csv
import hashlib
import json
import math
import os
import random
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from backend.ode_model import rates
from backend.stochastic import PAIRS, direct_ssa, integer_initial, propensities

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / 'data/harness/bridge-sensitivity'
SUMMARY = ROOT / 'study/44-bridge-sensitivity-summary.json'
SCALES = .8 + (np.arange(8) + .5) / 8 * .4
MULTIPLIERS = [float(10 ** x) for x in [-1, -.5, 0, .5, 1]]
SLOPES = [.5, .75, 1., 1.5, 2.]
REPEATS = 12  # Per MEK stratum; fixed-MEK arm has the same total, 96.
SEED = 20261227
BOOTSTRAPS = 2000
TIMES = np.arange(0., 7201., 5.)
PRESERVE = ['backend/ode_model.py', 'backend/stochastic.py', 'backend/population.py',
            'backend/main.py', 'backend/g12d.py', 'molbind/cellular.py', 'molbind/series.py',
            'data/models/g12d-series/model.joblib',
            'data/models/g12d-cellular-series/model.joblib']


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + '\n')
    temporary.replace(path)


def hashes():
    return {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in PRESERVE}


def upstream(ratio, multiplier, slope):
    return 1. / (1. + (ratio / multiplier) ** slope)


def reference(counts, drive):
    initial = counts.astype(float)  # Omega=1 throughout this experiment.
    def augmented(t, y):
        return [*rates(t, y[:8], drive, 1.), y[7]]
    solution = solve_ivp(augmented, (0., 7200.), [*initial, 0.], t_eval=TIMES,
                         method='DOP853', rtol=1e-9, atol=1e-11)
    y = solution.y[:8]
    if not solution.success or not np.isfinite(solution.y).all() or y.min() < -1e-6:
        raise RuntimeError('ODE numerical failure')
    error = max(float(abs(y[a:b].sum(axis=0) - initial[a:b].sum()).max())
                for a, b in [(0, 2), (2, 5), (5, 8)])
    if error > 1e-6:
        raise RuntimeError('ODE conservation failure')
    return dict(auc=float(solution.y[-1, -1]),
                sampled_auc=float(np.trapezoid(y[-1], TIMES)), conservation_error=error)


def ode_row(drive, controls):
    mixed = []
    sampling_error = 0.
    for counts in [integer_initial(1., float(s)) for s in SCALES] + [integer_initial(1., 1.)]:
        key = tuple(int(x) for x in counts)
        control = controls[key]
        treated = control if drive == 1. else reference(counts, drive)
        reduction = 1. - treated['auc'] / control['auc']
        sampled = 1. - treated['sampled_auc'] / control['sampled_auc']
        sampling_error = max(sampling_error, abs(reduction - sampled))
        mixed.append(reduction)
    return dict(drive=drive, mek_reductions=mixed[:8], fixed_mek_reduction=mixed[-1],
                mek_ode_sd=float(np.std(mixed[:8])),
                mek_ode_min=min(mixed[:8]), mek_ode_max=max(mixed[:8]),
                max_5s_auc_reduction_difference=sampling_error)


def mixed_variance(matrix):
    """Unbiased finite-stratum mixture variance estimate, not iid row variance."""
    m, n = matrix.shape
    within = float(matrix.var(axis=1, ddof=1).mean())
    between_raw = float(matrix.mean(axis=1).var(ddof=0)) - (1 - 1 / m) * within / n
    return within, between_raw, within + between_raw


def stochastic_task(task):
    """Independent arms; reuse seed schedule across drives for reproducibility."""
    key, drive, control_aucs = task
    start = time.perf_counter()
    mixed, fixed = [], []
    events = 0
    for arm, scales in [(0, SCALES), (1, [1.])]:
        for group, scale in enumerate(scales):
            counts = integer_initial(1., float(scale))
            control = control_aucs[tuple(int(x) for x in counts)]
            records = []
            n = REPEATS if arm == 0 else len(SCALES) * REPEATS
            for repetition in range(n):
                sequence = np.random.SeedSequence([SEED, arm, group, repetition])
                seed = int(sequence.generate_state(1, dtype=np.uint64)[0])
                states, used, area = direct_ssa(counts,
                    lambda state: propensities(state, 1., drive), PAIRS,
                    np.array([0., 7200.]), random.Random(seed), 2_000_000)
                if states.min() < 0:
                    raise RuntimeError('SSA negativity')
                for a, b in [(0, 2), (2, 5), (5, 8)]:
                    if not np.all(states[a:b].sum(axis=0) == counts[a:b].sum()):
                        raise RuntimeError('SSA conservation failure')
                records.append(dict(seed=str(seed), events=used, auc=area,
                                    reduction=1. - area / control))
                events += used
            if arm == 0:
                mixed.append(dict(mek_scale=float(scale), initial_counts=counts.tolist(),
                                  control_auc=control, records=records))
            else:
                fixed = records
    matrix = np.array([[r['reduction'] for r in group['records']] for group in mixed])
    fixed_values = np.array([r['reduction'] for r in fixed])
    within, between_raw, total = mixed_variance(matrix)
    fixed_variance = float(fixed_values.var(ddof=1))
    rng = np.random.default_rng(SEED + 900)
    differences = []
    for _ in range(BOOTSTRAPS):
        indices = rng.integers(0, REPEATS, size=matrix.shape)
        resampled = np.take_along_axis(matrix, indices, axis=1)
        fv = rng.choice(fixed_values, size=len(fixed_values), replace=True)
        differences.append(mixed_variance(resampled)[2] - float(fv.var(ddof=1)))
    low, high = np.quantile(differences, [.025, .975])
    summary = dict(drive=drive, fixed_ssa_sd=math.sqrt(fixed_variance),
        mixed_ssa_sd=math.sqrt(total), within_variance=within,
        between_variance_raw=between_raw, mixed_minus_fixed_variance=total - fixed_variance,
        exploratory_bootstrap_difference_95=[float(low), float(high)],
        difference_status='mixed_larger' if low > 0 else 'fixed_larger' if high < 0 else 'unresolved',
        fixed_reduction_mean=float(fixed_values.mean()), mixed_reduction_mean=float(matrix.mean()),
        trajectories=len(fixed_values) + matrix.size, events=events,
        elapsed_s=round(time.perf_counter() - start, 3))
    result = dict(summary=summary, mixed=mixed, fixed=fixed)
    write_json(RAW / f'ssa-{key}.json', result)
    return key, summary


def plot(rows):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5), constrained_layout=True)
    primary = [r for r in rows if r['dose_label'] == '1x_cellular_IC50']
    for ax, column, title in zip(axes, ['mek_ode_sd', 'fixed_ssa_sd'],
            ['MEK-only ODE variation', 'Reaction variation at fixed MEK']):
        z = np.array([[100 * next(r[column] for r in primary
            if r['slope'] == h and r['multiplier'] == a) for a in MULTIPLIERS] for h in SLOPES])
        im = ax.imshow(z, origin='lower', aspect='auto', cmap='Blues')
        for i in range(len(SLOPES)):
            for j in range(len(MULTIPLIERS)):
                ax.text(j, i, f'{z[i,j]:.3f}', ha='center', va='center', fontsize=8,
                        color='white' if z[i,j] > .6 * z.max() else 'black')
        ax.set_xticks(range(5), ['0.1', '0.316', '1', '3.16', '10'])
        ax.set_yticks(range(5), [str(h) for h in SLOPES])
        ax.set_xlabel('Assumed upstream / cellular IC50 multiplier')
        ax.set_ylabel('Assumed bridge slope')
        ax.set_title(title)
        fig.colorbar(im, ax=ax, label='AUC reduction SD (percentage points)')
    fig.suptitle('Exploratory bridge grid; dose = RF cellular IC50; Omega=1; 120 min')
    fig.savefig(ROOT / 'study/44-bridge-sensitivity.png', dpi=170)
    plt.close(fig)


def main():
    from molbind.series import series_info
    from molbind.cellular import predict_cellular
    RAW.mkdir(parents=True, exist_ok=True)
    before = hashes()
    example = series_info()['examples'][0]
    prediction = predict_cellular(example['smiles'])
    if not prediction['in_domain'] or prediction['cellular_ic50_nM'] is None:
        raise RuntimeError('Example outside cellular model domain')
    ic50 = prediction['cellular_ic50_nM']
    doses = [('current_10nM', 10. / ic50), ('0.1x_cellular_IC50', .1),
             ('1x_cellular_IC50', 1.), ('10x_cellular_IC50', 10.)]
    design = dict(created_utc=datetime.now(timezone.utc).isoformat(),
        status='exploratory_not_calibrated', prediction=prediction, example=example,
        formula='drive = 1 / (1 + (C / (alpha * RF_cellular_IC50)) ** h)',
        multiplier_grid=MULTIPLIERS, slope_grid=SLOPES, reference=dict(alpha=1., h=1.),
        range_evidence='Alpha 0.1-10 and h 0.5-2 are investigator-selected exploration, not measured bounds.',
        doses=[dict(label=name, ratio=r, dose_nM=r * ic50) for name, r in doses],
        primary_dose='1x_cellular_IC50',
        ssa_design='Full 25 primary grid points, one existing 10nM reference and no-drug control. Deduplicate identical drives.',
        duration_min=120, omega=1., mek_scales=SCALES.tolist(),
        repeats_per_mek=REPEATS, fixed_arm_repeats=8 * REPEATS, root_seed=SEED,
        seed_design='Independent arms/strata/repeats; identical schedule reused across drives, hence scenarios correlated.',
        endpoint='1 - event-exact treated SSA AUC / matched integrated untreated ODE AUC; ODE uses integrated AUC.',
        primary_comparison='MEK-only deterministic SD vs fixed-MEK SSA SD; not additive variance contributions.',
        secondary_comparison='Stratified mixture variance vs fixed-MEK SSA variance; corrected between-stratum estimate retained signed.',
        bootstrap=dict(repeats=BOOTSTRAPS, method='Percentile, within-stratum resampling plus independent fixed-arm resampling.',
            scope='Exploratory pointwise sampling uncertainty; no simultaneous coverage or biological uncertainty.'),
        baseline_interpretation='Stimulated drug-free oscillatory reference, not measured AGS pretreatment equilibrium.',
        limitations=['No measured alpha, h, MEK distribution or Omega.',
            'Only constant exposure and full upstream inhibition assumed; Emax, delay and phase uncertainty not swept.',
            'Only one RF example; relative-dose scenarios share the same dimensionless bridge for all compounds.',
            'No actual AGS time-course or single-cell validation; no clinical or cell-death prediction.',
            'RF uncertainty not propagated; RF kept fixed.',
            'High computational doses may exceed the assay range; not experimental recommendations.'],
        before_hashes=before)
    write_json(RAW / 'design-before-run.json', design)
    print('DESIGN SAVED BEFORE RUN', flush=True)
    controls = {}
    for scale in [*SCALES, 1.]:
        counts = integer_initial(1., float(scale)); key = tuple(int(x) for x in counts)
        controls[key] = reference(counts, 1.)
    rows, cache = [], {}
    for name, ratio in doses:
        for alpha in MULTIPLIERS:
            for h in SLOPES:
                drive = upstream(ratio, alpha, h)
                key = f'{drive:.14f}'
                if key not in cache:
                    cache[key] = ode_row(drive, controls)
                rows.append(dict(dose_label=name, dose_nM=ratio * ic50,
                    dose_over_cellular_ic50=ratio, multiplier=alpha, slope=h, drive_key=key,
                    **cache[key]))
        print('ODE DONE', name, flush=True)
    write_json(RAW / 'ode-grid.json', rows)
    chosen = {r['drive_key']: r['drive'] for r in rows if r['dose_label'] == '1x_cellular_IC50'}
    reference_row = next(r for r in rows if r['dose_label'] == 'current_10nM'
                         and r['multiplier'] == 1. and r['slope'] == 1.)
    chosen[reference_row['drive_key']] = reference_row['drive']
    chosen['no-drug'] = 1.
    controls_scalar = {k: v['auc'] for k, v in controls.items()}
    ssa = {}
    with ProcessPoolExecutor(max_workers=min(4, os.cpu_count() or 1)) as pool:
        futures = [pool.submit(stochastic_task, (k, d, controls_scalar)) for k, d in chosen.items()]
        for future in as_completed(futures):
            key, result = future.result(); ssa[key] = result
            print('SSA DONE', len(ssa), '/', len(chosen), key,
                  'fixed SD', round(100 * result['fixed_ssa_sd'], 3),
                  result['difference_status'], flush=True)
            write_json(RAW / 'ssa-checkpoint.json', ssa)
    for row in rows:
        # Secondary dose rows never inherit SSA inference from the main-dose
        # cohort, even if a drive coincides numerically.
        if row['dose_label'] == '1x_cellular_IC50' or row is reference_row:
            row.update(ssa[row['drive_key']])
            row['ode_sd_below_fixed_ssa_sd'] = row['mek_ode_sd'] < row['fixed_ssa_sd']
    scalar_columns = ['dose_label', 'dose_nM', 'dose_over_cellular_ic50', 'multiplier', 'slope',
        'drive', 'fixed_mek_reduction', 'mek_ode_sd', 'mek_ode_min', 'mek_ode_max',
        'max_5s_auc_reduction_difference', 'fixed_ssa_sd', 'mixed_ssa_sd',
        'between_variance_raw', 'mixed_minus_fixed_variance', 'difference_status',
        'ode_sd_below_fixed_ssa_sd']
    with (ROOT / 'study/44-bridge-sensitivity-grid.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=scalar_columns, extrasaction='ignore')
        writer.writeheader(); writer.writerows(rows)
    primary = [r for r in rows if r['dose_label'] == '1x_cellular_IC50']
    after = hashes()
    summary = dict(design=design, primary_grid=primary, current_10nM_reference=reference_row,
        no_drug_ssa=ssa['no-drug'],
        counts=dict(primary_grid=len(primary), ode_grid=len(rows), unique_ssa_drives=len(ssa),
            trajectories=sum(r['trajectories'] for r in ssa.values()),
            events=sum(r['events'] for r in ssa.values()),
            ode_sd_below_fixed_ssa_sd=sum(r['ode_sd_below_fixed_ssa_sd'] for r in primary),
            mixed_larger=sum(r['difference_status'] == 'mixed_larger' for r in primary),
            fixed_larger=sum(r['difference_status'] == 'fixed_larger' for r in primary),
            unresolved=sum(r['difference_status'] == 'unresolved' for r in primary)),
        max_5s_auc_reduction_difference=max(r['max_5s_auc_reduction_difference'] for r in rows),
        after_hashes=after, preserved=before == after,
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    if not summary['preserved']:
        raise RuntimeError('Production code or model changed during experiment')
    write_json(SUMMARY, summary)
    plot(rows)
    print(json.dumps(summary['counts'], indent=2), flush=True)


if __name__ == '__main__':
    main()
