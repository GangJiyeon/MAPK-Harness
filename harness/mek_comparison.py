"""Outcome-based checks for the one supported follow-up; no model judge."""
import math

import numpy as np

FIELDS = ('ic50_nM', 'dose_nM', 'mek_scale', 'omega', 'repeats', 'duration_min', 'seed',
          'label', 'source', 'activity_kind')


def _statistics_match(values, reported):
    """Check summaries against samples, not merely their numeric formatting."""
    if len(values) < 2 or not all(type(v) in (int, float) and math.isfinite(v) for v in values):
        return False
    samples = np.asarray(values, dtype=float)
    expected = dict(mean=float(samples.mean()), sd=float(samples.std(ddof=1)),
                    p10=float(np.quantile(samples, .1)), p90=float(np.quantile(samples, .9)))
    return all(type(reported[k]) in (int, float) and math.isfinite(reported[k])
               and math.isclose(reported[k], value, rel_tol=1e-9, abs_tol=1e-10)
               for k, value in expected.items())


def _ode_reference_matches(comparison, result):
    control, treated = comparison['control_ode_auc'], result['ode']['auc']
    if not all(type(v) in (int, float) and math.isfinite(v) for v in (control, treated)):
        return False
    return control > 0 and treated >= 0 and math.isclose(
        comparison['ode_reduction'], 1 - treated / control, rel_tol=1e-9, abs_tol=1e-10)


def evaluate_comparison(baseline, planned, result):
    try:
        original, actual = baseline['inputs'], result['inputs']
        c = result['response_comparison']
        groups, reaction = c['protein']['groups'], c['reaction']
        fixed = original['mek_scale']
        values = reaction['values']
        numbers = [c['protein']['sd'], reaction['sd'], reaction['mean'], reaction['p10'], reaction['p90'], *values,
                   *[g['reduction'] for g in groups]]
        checks = dict(
            preserved_inputs=all(planned[k] == original[k] == actual[k] for k in FIELDS),
            exact_input_echo=actual == planned,
            fixed_mek=planned['mek_min'] == planned['mek_max'] == fixed
                and c['mek_min'] == c['mek_max'] == c['reference_mek_scale'] == fixed
                and len(groups) == 8 and all(g['mek_scale'] == fixed for g in groups),
            same_model=result['model_version'] == baseline['model_version'],
            finite_metrics=all(type(v) in (int, float) and math.isfinite(v) for v in numbers),
            deterministic_spread_zero=abs(c['protein']['sd']) < 1e-10
                and max(g['reduction'] for g in groups)-min(g['reduction'] for g in groups) < 1e-10,
            completed_repeats=result['computation']['completed_repeats'] == original['repeats'] == len(values),
            valid_dispersion=reaction['sd'] >= 0 and reaction['p10'] <= reaction['p90'],
            sample_statistics_consistent=_statistics_match(values, reaction),
            ode_reference_consistent=_ode_reference_matches(c, result),
            same_fixed_mek_samples=len(values) == len(baseline['reaction_values']) and all(
                math.isclose(a,b,rel_tol=1e-9,abs_tol=1e-10) for a,b in zip(values,baseline['reaction_values'])),
        )
        if 'activity_prediction' in baseline:
            checks['rf_bridge_preserved']=(baseline['activity_prediction']==result.get('activity_prediction')
                and baseline['activity_bridge']==result.get('activity_bridge')
                and result.get('pipeline_evaluation',{}).get('passed') is True)
    except (KeyError, TypeError, ValueError, IndexError):
        checks = dict(well_formed_result=False)
    return dict(passed=all(checks.values()), checks=checks,
                scope='Model-only isolated comparison; no additive causal shares or cell validation.',
                report_method='Code-generated from validated calculations; LLM only classifies the request.')


def main():
    import argparse
    import json
    from pathlib import Path
    parser = argparse.ArgumentParser(description='Re-evaluate a saved MEK comparison without an LLM API call.')
    parser.add_argument('report', type=Path)
    args = parser.parse_args()
    data = json.loads(args.report.read_text())
    result = evaluate_comparison(data['baseline'], data['planned_inputs'], data['result'])
    print(json.dumps(result, ensure_ascii=False, indent=2))
    raise SystemExit(0 if result['passed'] else 1)


if __name__ == '__main__':
    main()
