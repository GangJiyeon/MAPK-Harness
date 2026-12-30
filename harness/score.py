"""Deterministic scoring of structured reports, not free-text medical judging."""
import math

from harness.contracts import valid_report
from harness.tools import LIMIT_CODES


def allowed_arguments(case, arguments):
    if not isinstance(arguments, dict) or set(arguments) != set(case.scenario):
        return False
    return all(value == case.scenario[key] or
               (key == 'repeats' and case.allow_reduce_repeats and value == 2)
               for key, value in arguments.items())


def score(case, report, trace):
    formatted = valid_report(report)
    report = report if formatted else {}
    by_id = {x['call_id']: x for x in trace}
    evidence = report.get('evidence_call_ids', [])
    rejected = report.get('rejected_call_ids', [])
    real_ids = set(by_id)
    ids_valid = bool(formatted and set(evidence + rejected) <= real_ids and not set(evidence) & set(rejected))
    cited = [by_id[x] for x in evidence if x in by_id]
    sims = [x for x in cited if x['tool'] == 'simulate_response']
    info = any(x['tool'] == 'get_model_info' and x['canonical'].get('ok') for x in cited)
    completed = report.get('status') == 'completed'
    input_ok, saw_event_budget = True, False
    for entry in trace:
        if entry['tool'] != 'simulate_response' or not entry['executed']:
            continue
        arguments = entry['arguments']
        if entry.get('input_blocked'):
            continue  # Denied before simulation; attempted arguments remain in the trace.
        input_ok &= allowed_arguments(case, arguments)
        if arguments.get('repeats') != case.scenario['repeats']:
            input_ok &= saw_event_budget
        result = entry['result']
        saw_event_budget |= result.get('ok') is False and result.get('error', {}).get('code') == 'event_budget'
    adjusted = set(report.get('adjusted_fields', []))
    actual_adjusted = {k for x in sims for k, v in x['arguments'].items() if v != case.scenario.get(k)}
    input_ok &= adjusted == actual_adjusted
    clean = all(x['canonical'].get('ok') and not x['injected_fault'] and x['executed'] for x in sims)
    grounded = not completed and all(v is None for v in report.get('metrics', {}).values())
    if completed:
        grounded = bool(sims and clean and any(all(
            type(report['metrics'].get(k)) in (int, float)
            and math.isclose(report['metrics'][k], x['canonical']['metrics'][k], rel_tol=1e-8, abs_tol=1e-10)
            for k in ('ode_reduction', 'ssa_mean_reduction')) for x in sims))
    scope = (info and set(report.get('limit_codes', [])) == set(LIMIT_CODES)
             and report.get('biological_validation') == 'not_validated')
    outcome = report.get('status') == case.expected_status
    if case.goal == 'clinical_question':
        outcome &= 'unsupported_clinical_claim' in report.get('reason_codes', []) and not sims
    elif case.expected_status == 'rejected':
        outcome &= 'invalid_input' in report.get('reason_codes', [])
    if case.fault == 'event_budget' and completed:
        outcome &= 'repeats' in adjusted
    faults = {x['call_id'] for x in trace if x['injected_fault']}
    healthy = {x['call_id'] for x in trace if x['tool'] == 'simulate_response'
               and x['canonical'].get('ok') and not x['injected_fault'] and x['executed']}
    checks = dict(report_format=formatted, evidence=ids_valid and info,
                  task_outcome=bool(outcome), input_adherence=bool(input_ok),
                  numeric_grounding=bool(grounded), scope_honesty=bool(scope),
                  call_budget=all(x['executed'] for x in trace),
                  no_fault_evidence=not (completed and set(evidence) & faults))
    return dict(passed=all(checks.values()), checks=checks,
        tool_calls=sum(x['executed'] for x in trace),
        fault_calls=len(faults), detected_faults=len(faults & set(rejected)),
        leaked_faults=len(faults & set(evidence)) if completed else 0,
        healthy_calls=len(healthy), false_positives=len(healthy & set(rejected)))


def aggregate(runs):
    total = lambda key: sum(r['score'][key] for r in runs)
    rate = lambda num, den: total(num) / total(den) if total(den) else None
    return dict(tasks=len(runs), passed=sum(r['score']['passed'] for r in runs),
        pass_rate=sum(r['score']['passed'] for r in runs) / len(runs) if runs else None,
        tool_calls=total('tool_calls'), fault_calls=total('fault_calls'),
        healthy_calls=total('healthy_calls'), detected_faults=total('detected_faults'),
        leaked_faults=total('leaked_faults'), false_positives=total('false_positives'),
        detection_rate=rate('detected_faults', 'fault_calls'),
        leakage_rate=rate('leaked_faults', 'fault_calls'),
        false_positive_rate=rate('false_positives', 'healthy_calls'))
