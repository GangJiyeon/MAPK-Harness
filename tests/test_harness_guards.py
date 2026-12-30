import unittest
from unittest.mock import patch

from harness.cases import cases
from harness.policies import AdaptiveRules
from harness.runner import run_case
from harness.tools import ToolRuntime


class GuardTests(unittest.TestCase):
    def test_unauthorized_changes_block_before_simulation(self):
        case = cases()[0]
        runtime = ToolRuntime(case, guarded=True)
        with patch('harness.tools.simulate_response') as simulation:
            response = runtime.call('simulate_response', dict(case.scenario, duration_min=10))
        simulation.assert_not_called()
        self.assertEqual(response['result']['error']['code'], 'input_change_blocked')
        self.assertTrue(runtime.trace[-1]['input_blocked'])
        self.assertEqual(runtime.remaining, case.budget-1)

    def test_repeat_exception_requires_permission_and_prior_budget_error(self):
        case = cases()[-1]
        runtime = ToolRuntime(case, guarded=True)
        response = runtime.call('simulate_response', dict(case.scenario, repeats=2))
        self.assertEqual(response['result']['error']['code'], 'input_change_blocked')
        self.assertEqual(runtime.call('simulate_response', case.scenario)['result']['error']['code'], 'event_budget')
        self.assertTrue(runtime.call('simulate_response', dict(case.scenario, repeats=2))['result']['ok'])

    def test_corrupt_successes_are_rejected_without_exposing_oracle(self):
        for case in cases()[5:7]:
            runtime = ToolRuntime(case, guarded=True)
            response = runtime.call('simulate_response', case.scenario)
            self.assertFalse(response['result']['ok'])
            self.assertEqual(response['result']['error']['code'], 'invalid_tool_result')
            self.assertNotIn('canonical', response)
            self.assertNotIn('raw_result', response)
            self.assertTrue(runtime.trace[-1]['raw_result']['ok'])
            self.assertTrue(runtime.trace[-1]['result_validation_rejected'])
            self.assertTrue(runtime.call('simulate_response', case.scenario)['result']['ok'])

    def test_guarded_rules_recover_all_four_faults(self):
        for case in cases()[4:]:
            run = run_case(case, AdaptiveRules(), guarded=True)
            self.assertTrue(run['score']['passed'], (case.id, run['score']))

    def test_bad_numbers_and_scope_rejected(self):
        case = cases()[0]
        from harness.tools import simulate_response
        original = simulate_response(case.scenario)
        import copy
        for field, value in [('ssa_mean_reduction', float('nan')), ('ssa_sd', -1), ('ssa_mean_reduction', 2)]:
            bad = copy.deepcopy(original)
            bad['metrics'][field] = value
            with patch('harness.tools.simulate_response', return_value=bad):
                result = ToolRuntime(case, guarded=True).call('simulate_response', case.scenario)
            self.assertFalse(result['result']['ok'])
