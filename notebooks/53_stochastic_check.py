"""Reproduce three computational scenarios, not a biological calibration.

Run: .venv/bin/python -m notebooks.53_stochastic_check
"""
import json
from pathlib import Path

from backend.stochastic import run_stochastic


def main():
    rows = []
    for omega in (.1, 1, 10):
        result = run_stochastic(dict(dose_nM=10, ic50_nM=10, mek_scale=1,
            omega=omega, repeats=8, seed=42, duration_min=120))
        row = dict(inputs=result['inputs'], model_version=result['model_version'],
            initial_counts=result['initial_counts'],
            effective_initial_nM=result['effective_initial_nM'],
            ode_auc=result['ode']['auc'], sampled_auc=result['sampled_auc'],
            exact_event_auc=result['auc'], computation=result['computation'],
            comparison=result['comparison'])
        rows.append(row)
        print(f"Omega={omega}: {result['computation']['events']} events, "
              f"{result['computation']['elapsed_s']} s")
    target = Path(__file__).resolve().parents[1] / 'study/29-stochastic-scenarios.json'
    target.write_text(json.dumps(dict(
        scope='Computational scenarios only; eight repeats are not a convergence study.',
        auc_unit='nM*s', scenarios=rows), ensure_ascii=False, indent=2) + '\n')


if __name__ == '__main__':
    main()
