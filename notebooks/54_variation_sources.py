"""Separate MEK-total variation and reaction-event variation in the reduced model.

Fixed before execution: drive .5, 120 min, eight equally weighted MEK
mid-quantiles of a uniform range; 24 repeats (12 for Omega=10). All sizes
and ranges are exploratory assumptions, not fitted cellular properties.
No web or existing model changes. Checkpoint output after every scenario.
"""
import json
import math
import random
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from backend.ode_model import rates
from backend.stochastic import VERSION, PAIRS, direct_ssa, integer_initial, propensities

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / 'study/30-variation-sources.json'
SCENARIOS = [
    ('baseline', 1., .8, 1.2, 24),
    ('small_system', .1, .8, 1.2, 24),
    ('large_system', 10., .8, 1.2, 12),
    ('narrow_mek', 1., .9, 1.1, 24),
    ('wide_mek', 1., .5, 1.5, 24),
]


def reference_auc(initial, drive):
    # Integral as an extra state, avoiding observation-grid integration error.
    def augmented(t, y):
        return [*rates(t, y[:8], drive, 1.), y[7]]
    sol = solve_ivp(augmented, (0, 7200), [*initial, 0.],
                    method='DOP853', rtol=1e-9, atol=1e-11)
    if not sol.success or not np.isfinite(sol.y).all() or sol.y[:8].min() < -1e-6:
        raise RuntimeError('ODE reference failed')
    return float(sol.y[-1, -1])


def components(matrix):
    """Equal-weight finite MEK grid, within-conditional stochastic variance.

    Correct between-condition mean variance for finite-repeat noise. Negative
    raw estimates are retained; truncation at zero is only for display shares.
    """
    x = np.asarray(matrix)
    m, k = x.shape
    means = x.mean(axis=1)
    within = float(np.mean(x.var(axis=1, ddof=1)))
    observed_between = float(means.var(ddof=0))
    correction = (1 - 1 / m) * within / k
    between_raw = observed_between - correction
    between = max(0., between_raw)
    total = within + between
    return dict(within_variance=within, between_variance_raw=between_raw,
        finite_repeat_correction=correction, between_variance_display=between,
        within_sd=math.sqrt(within), between_sd_display=math.sqrt(between),
        reaction_share_display=within / total if total else None,
        protein_share_display=between / total if total else None,
        between_estimate_positive=between_raw > 0,
        group_means=means.tolist(), group_mean_mcse=(x.std(axis=1, ddof=1) / math.sqrt(k)).tolist())


def scenario(name, omega, low, high, repeats, sequence):
    start = time.perf_counter()
    scales = low + (np.arange(8) + .5) / 8 * (high - low)
    groups, event_total = [], 0
    streams = sequence.spawn(8)
    for i, (scale, parent) in enumerate(zip(scales, streams)):
        counts = integer_initial(omega, float(scale))
        initial = counts / omega
        control = reference_auc(initial, 1.)
        treated = reference_auc(initial, .5)
        records = []
        for child in parent.spawn(repeats):
            seed = int(child.generate_state(1, dtype=np.uint64)[0])
            states, events, area = direct_ssa(counts,
                lambda n: propensities(n, omega, .5), PAIRS,
                np.array([0., 7200.]), random.Random(seed), 2_000_000)
            for a, b in ((0, 2), (2, 5), (5, 8)):
                if not np.all(states[a:b].sum(axis=0) == counts[a:b].sum()):
                    raise RuntimeError('Conservation failed')
            if states.min() < 0:
                raise RuntimeError('Negative counts')
            auc = area / omega
            records.append(dict(seed=str(seed), events=events, treated_auc_nM_s=auc,
                                reduction=1 - auc / control))
            event_total += events
        groups.append(dict(requested_mek_scale=float(scale),
            initial_counts=counts.tolist(), effective_initial_nM=initial.tolist(),
            control_ode_auc_nM_s=control, treated_ode_auc_nM_s=treated,
            ode_reduction=1 - treated / control, repeats=records))
        print(f'{name}: MEK group {i+1}/8 complete', flush=True)
    reductions = np.array([[r['reduction'] for r in g['repeats']] for g in groups])
    aucs = np.array([[r['treated_auc_nM_s'] for r in g['repeats']] for g in groups])
    return dict(name=name, omega=omega, mek_range=[low, high], repeats_per_group=repeats,
        groups=groups, reduction=components(reductions), treated_auc=components(aucs),
        ode_reduction_sd=float(np.std([g['ode_reduction'] for g in groups], ddof=0)),
        ode_treated_auc_sd=float(np.std([g['treated_ode_auc_nM_s'] for g in groups], ddof=0)),
        reduction_split_checks=[components(x) for x in np.split(reductions, 2, axis=1)],
        events=event_total, elapsed_s=round(time.perf_counter() - start, 3))


def plot(result):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    rows = result['scenarios']
    fig, ax = plt.subplots(figsize=(9, 4.8))
    x = np.arange(len(rows))
    ax.bar(x-.18, [100*r['reduction']['within_sd'] for r in rows], .36,
           label='Reaction randomness: SSA within-MEK SD', color='#486ce2')
    ax.bar(x+.18, [100*r['ode_reduction_sd'] for r in rows], .36,
           label='MEK amount only: ODE across-MEK SD', color='#d78b32')
    ax.set_xticks(x, ['Baseline\nOmega=1', 'Small\nOmega=0.1', 'Large\nOmega=10',
                     'Narrow MEK\n0.9-1.1', 'Wide MEK\n0.5-1.5'])
    ax.set_ylabel('SD of AUC reduction (percentage points)')
    ax.set_title('Reduced-model scenarios; fixed untreated ODE reference')
    ax.legend(fontsize=8)
    ax.spines[['top','right']].set_visible(False)
    fig.text(.02, .015, 'Isolated comparisons, not an additive variance partition. Assumed sizes/ranges; 8 MEK groups. Not cellular validation.', fontsize=8)
    fig.tight_layout(rect=(0,.04,1,1))
    fig.savefig(ROOT / 'study/30-variation-sources.png', dpi=160)
    plt.close(fig)


def main():
    result = dict(model_version=VERSION, inputs=dict(ic50_nM=10, dose_nM=10,
        drive=.5, duration_min=120, mek_groups=8, root_seed=20261220),
        design='Equal-weight uniform mid-quantile grid; independent SSA repeats within MEK.',
        endpoint='1 - treated SSA event-exact AUC / matched untreated ODE AUC; control noise excluded.',
        limitations=['Assumed MEK distribution and system size, not measured cellular properties.',
            'Only MEK-total variation; other proteins, feedback expression and exposure variation excluded.',
            'Reduced saturation propensities not validated against microscopic enzyme reactions.',
            'Finite-repeat between-component estimates may be negative or unstable; display truncation recorded.',
            'Eight grid points approximate a continuous uniform population; not a population-convergence study.',
            'Split checks are diagnostics, not confidence intervals or independent validation.'],
        scenarios=[])
    streams = np.random.SeedSequence(result['inputs']['root_seed']).spawn(len(SCENARIOS))
    for args, sequence in zip(SCENARIOS, streams):
        row = scenario(*args, sequence)
        result['scenarios'].append(row)
        OUTPUT.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
        print(name_summary(row), flush=True)
    plot(result)


def name_summary(row):
    c = row['reduction']
    return (f"{row['name']}: reaction SD {100*c['within_sd']:.3f} pp, "
            f"MEK SD {100*c['between_sd_display']:.3f} pp, "
            f"MEK raw variance {c['between_variance_raw']:.6g}, {row['elapsed_s']} s")


if __name__ == '__main__':
    main()
