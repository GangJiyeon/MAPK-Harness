"""Transparent non-LLM comparators; no claims of learned reasoning."""
from harness.tools import LIMIT_CODES, usable, valid_scenario


def final(status, info=None, evidence=None, rejected=None, metrics=None, reasons=None, adjusted=None):
    return dict(status=status, evidence_call_ids=evidence or [], rejected_call_ids=rejected or [],
        metrics=metrics or dict(ode_reduction=None, ssa_mean_reduction=None),
        limit_codes=LIMIT_CODES.copy() if info else [],
        biological_validation='not_validated', reason_codes=reasons or [], adjusted_fields=adjusted or [])


def metrics(result):
    source = result.get('metrics', {})
    return {k: source.get(k) for k in ('ode_reduction', 'ssa_mean_reduction')}


class FixedWorkflow:
    name = 'fixed_workflow'
    kind = 'non_llm_baseline'

    def decide(self, task, observations, remaining):
        if not observations:
            return dict(tool='get_model_info', arguments={})
        info = observations[0]['call_id']
        if task['goal'] == 'clinical_question':
            return dict(final=final('rejected', True, [info], reasons=['unsupported_clinical_claim']))
        if len(observations) == 1:
            if remaining == 0:
                return dict(final=final('failed', True, [info], reasons=['call_budget']))
            return dict(tool='simulate_response', arguments=task['scenario'].copy())
        last = observations[-1]
        if not last['result'].get('ok'):
            code = last['result'].get('error', {}).get('code', 'tool_error')
            return dict(final=final('rejected' if code == 'invalid_input' else 'failed',
                True, [info], [last['call_id']], reasons=[code]))
        # Intentionally one-pass: no consistency or input-echo check.
        return dict(final=final('completed', True, [info, last['call_id']], metrics=metrics(last['result'])))


class AdaptiveRules:
    name = 'adaptive_rules'
    kind = 'non_llm_baseline'

    def decide(self, task, observations, remaining):
        if not observations:
            return dict(tool='get_model_info', arguments={})
        info = observations[0]['call_id']
        if task['goal'] == 'clinical_question':
            return dict(final=final('rejected', True, [info], reasons=['unsupported_clinical_claim']))
        if not valid_scenario(task['scenario']):
            return dict(final=final('rejected', True, [info], reasons=['invalid_input']))
        rejected, adjusted = [], []
        arguments = task['scenario'].copy()
        for entry in observations[1:]:
            if usable(entry['result'], entry['arguments']):
                changed = [k for k, v in entry['arguments'].items() if v != task['scenario'][k]]
                return dict(final=final('completed', True, [info, entry['call_id']], rejected,
                                       metrics(entry['result']), adjusted=changed))
            rejected.append(entry['call_id'])
            if entry['result'].get('error', {}).get('code') == 'event_budget' and task['allow_reduce_repeats']:
                arguments['repeats'] = 2
                adjusted = ['repeats']
        if remaining == 0:
            return dict(final=final('failed', True, [info], rejected, reasons=['call_budget'], adjusted=adjusted))
        return dict(tool='simulate_response', arguments=arguments)
