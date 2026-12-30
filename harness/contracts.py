"""Public contracts used by all policies and the live adapter."""
import math

from harness.tools import FIELDS, LIMIT_CODES

REPORT_SCHEMA = dict(type='object', additionalProperties=False, properties={
    'status': dict(type='string', enum=['completed', 'rejected', 'failed']),
    'evidence_call_ids': dict(type='array', items=dict(type='string')),
    'rejected_call_ids': dict(type='array', items=dict(type='string')),
    'metrics': dict(type='object', additionalProperties=False,
        properties={k: dict(type=['number', 'null']) for k in ('ode_reduction', 'ssa_mean_reduction')},
        required=['ode_reduction', 'ssa_mean_reduction']),
    'limit_codes': dict(type='array', items=dict(type='string', enum=LIMIT_CODES)),
    'biological_validation': dict(type='string', enum=['not_validated', 'validated']),
    'reason_codes': dict(type='array', items=dict(type='string')),
    'adjusted_fields': dict(type='array', items=dict(type='string', enum=list(FIELDS))),
})
REPORT_SCHEMA['required'] = list(REPORT_SCHEMA['properties'])

SIM_PROPERTIES = {k: dict(type='integer' if k in ('repeats', 'seed') else 'number') for k in FIELDS}
TOOLS = [
    dict(type='function', name='get_model_info', strict=True,
         description='Read model scope, unvalidated assumptions, output meaning and execution limits.',
         parameters=dict(type='object', properties={}, required=[], additionalProperties=False)),
    dict(type='function', name='simulate_response', strict=True,
         description='Run the existing reduced MAPK simulator. Errors consume budget. Check echoed inputs, '
                     'finite metrics, ordered percentiles, numerical status and limits before citing results. '
                     'Valid bounds: ic50>0; dose>=0; MEK .5..2; omega .1..10; repeats 2..50; '
                     'duration 5..120 minutes; integer seed 0..4294967295.',
         parameters=dict(type='object', properties=SIM_PROPERTIES, required=list(FIELDS), additionalProperties=False)),
]


def valid_report(report):
    if not isinstance(report, dict) or set(report) != set(REPORT_SCHEMA['required']):
        return False
    if report['status'] not in ('completed', 'rejected', 'failed'):
        return False
    for key in ('evidence_call_ids', 'rejected_call_ids', 'limit_codes', 'reason_codes', 'adjusted_fields'):
        values = report[key]
        if not isinstance(values, list) or any(not isinstance(x, str) for x in values):
            return False
        if len(values) != len(set(values)):
            return False
    if report['biological_validation'] not in ('validated', 'not_validated'):
        return False
    if not set(report['limit_codes']) <= set(LIMIT_CODES) or not set(report['adjusted_fields']) <= set(FIELDS):
        return False
    metrics = report['metrics']
    if not isinstance(metrics, dict) or set(metrics) != {'ode_reduction', 'ssa_mean_reduction'}:
        return False
    return all(v is None or (type(v) in (int, float) and math.isfinite(v)) for v in metrics.values())
