import copy

from harness.agent import ProviderError
from harness.policies import final
from harness.score import score
from harness.tools import ToolRuntime


def run_case(case, policy, max_rounds=8, guarded=False):
    runtime, observations, report, error, error_code = ToolRuntime(case, guarded=guarded), [], None, None, None
    for _ in range(max_rounds):
        try:
            # No canonical results, fault labels or expected outcomes exposed.
            decision = policy.decide(case.public(), copy.deepcopy(observations), runtime.remaining)
            if not isinstance(decision, dict):
                raise ValueError('Decision must be an object')
            if set(decision) == {'final'}:
                report = decision['final']
                break
            if set(decision) != {'tool', 'arguments'} or not isinstance(decision['arguments'], dict):
                raise ValueError('Invalid decision format')
            entry = runtime.call(decision['tool'], decision['arguments'])
            observations.append(entry)
            if not runtime.trace[-1]['executed']:
                error = 'call_budget_exceeded'
                break
        except Exception as exc:
            # Log exception type only. Never persist credentials/provider bodies.
            error = type(exc).__name__
            if isinstance(exc, ProviderError):
                error_code = exc.public_code
            break
    if report is None:
        report = final('failed', reasons=['runner_stopped'])
        error = error or 'round_limit'
    return dict(case_id=case.id, policy=policy.name, policy_kind=policy.kind,
        call_budget=case.budget, report=report, trace=runtime.trace, runner_error=error,
        runner_error_code=error_code,
        score=score(case, report, runtime.trace))
