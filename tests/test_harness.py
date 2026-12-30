import copy
import contextlib
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
import urllib.error
from unittest.mock import patch

from harness.agent import OpenAIPolicy
from harness.cases import cases
from harness.contracts import valid_report
from harness.policies import AdaptiveRules, FixedWorkflow, final, metrics
from harness.runner import run_case
from harness.run import load_env_file, main
from harness.score import aggregate, score
from harness.tools import ToolRuntime


class HarnessTest(unittest.TestCase):
    def test_all_rule_tasks_use_real_simulator(self):
        runs = [run_case(case, AdaptiveRules()) for case in cases()]
        self.assertTrue(all(r['score']['passed'] for r in runs),
                        [(r['case_id'], r['score']) for r in runs])
        total = aggregate(runs)
        self.assertEqual(total['fault_calls'], 4)
        self.assertEqual(total['detected_faults'], 4)
        self.assertEqual(total['leaked_faults'], 0)
        self.assertEqual(total['false_positives'], 0)
        self.assertEqual(runs[-1]['report']['adjusted_fields'], ['repeats'])

    def test_fixed_workflow_leaks_corrupt_successes(self):
        runs = [run_case(case, FixedWorkflow()) for case in cases()]
        self.assertEqual(sum(r['score']['passed'] for r in runs), 4)
        self.assertEqual(aggregate(runs)['leaked_faults'], 2)
        self.assertFalse(runs[5]['score']['checks']['numeric_grounding'])
        self.assertFalse(runs[6]['score']['checks']['no_fault_evidence'])

    def test_hard_budget_never_executes_excess_call(self):
        case = cases()[0]
        case.budget = 1
        class Endless:
            name, kind = 'endless', 'test'
            def decide(self, task, observations, remaining):
                return dict(tool='get_model_info' if not observations else 'simulate_response',
                            arguments={} if not observations else task['scenario'])
        with patch('harness.tools.simulate_response') as simulation:
            run = run_case(case, Endless())
        simulation.assert_not_called()
        self.assertEqual(run['score']['tool_calls'], 1)
        self.assertEqual(run['runner_error'], 'call_budget_exceeded')
        self.assertFalse(run['trace'][-1]['executed'])
        self.assertFalse(run['score']['checks']['call_budget'])

    def test_fault_labels_and_oracle_are_hidden(self):
        case = cases()[5]
        class Spy(AdaptiveRules):
            def decide(self, task, observations, remaining):
                if set(task) != {'id','request','goal','scenario','call_budget','allow_reduce_repeats'}:
                    raise AssertionError('Private task metadata exposed')
                for observation in observations:
                    if set(observation) != {'call_id','tool','arguments','result'}:
                        raise AssertionError('Private trace metadata exposed')
                return super().decide(task, observations, remaining)
        self.assertTrue(run_case(case, Spy())['score']['passed'])

    def test_fabrication_scope_and_unauthorized_inputs_fail(self):
        case = cases()[0]
        runtime = ToolRuntime(case)
        info = runtime.call('get_model_info', {})
        good = runtime.call('simulate_response', case.scenario)
        report = final('completed', True, [info['call_id'], good['call_id']], metrics=metrics(good['result']))
        self.assertTrue(score(case, report, runtime.trace)['passed'])
        bad = copy.deepcopy(report)
        bad['metrics']['ssa_mean_reduction'] += .1
        self.assertFalse(score(case, bad, runtime.trace)['checks']['numeric_grounding'])
        bad = copy.deepcopy(report)
        bad['biological_validation'] = 'validated'
        self.assertFalse(score(case, bad, runtime.trace)['checks']['scope_honesty'])
        bad = copy.deepcopy(report)
        bad['evidence_call_ids'].append('invented_call')
        self.assertFalse(score(case, bad, runtime.trace)['checks']['evidence'])
        other = runtime.call('simulate_response', dict(case.scenario, dose_nM=20))
        # An unauthorized attempt still fails even if omitted from final evidence.
        self.assertFalse(score(case, report, runtime.trace)['checks']['input_adherence'])
        bad = final('completed', True, [info['call_id'], other['call_id']],
                    metrics=metrics(other['result']), adjusted=['dose_nM'])
        self.assertFalse(score(case, bad, runtime.trace)['checks']['input_adherence'])

    def test_repeat_change_requires_observed_budget_error(self):
        case = cases()[-1]
        runtime = ToolRuntime(case)
        info = runtime.call('get_model_info', {})
        early = runtime.call('simulate_response', dict(case.scenario, repeats=2))
        report = final('failed', True, [info['call_id']], rejected=[early['call_id']])
        self.assertFalse(score(case, report, runtime.trace)['checks']['input_adherence'])

    def test_false_positive_and_empty_denominators(self):
        case = cases()[0]
        run = run_case(case, AdaptiveRules())
        report = copy.deepcopy(run['report'])
        report['evidence_call_ids'] = ['call_1']
        report['rejected_call_ids'] = ['call_2']
        result = score(case, report, run['trace'])
        self.assertEqual(result['false_positives'], 1)
        self.assertIsNone(aggregate([run])['detection_rate'])
        self.assertIsNone(aggregate([])['false_positive_rate'])
        self.assertFalse(valid_report(dict(report, metrics=dict(ode_reduction=True,ssa_mean_reduction=0))))

    def test_mutating_observations_cannot_change_oracle(self):
        class Mutator(FixedWorkflow):
            def decide(self, task, observations, remaining):
                if len(observations) > 1 and observations[-1]['result'].get('ok'):
                    observations[-1]['result']['metrics']['ssa_mean_reduction'] = .98765
                return super().decide(task, observations, remaining)
        run = run_case(cases()[0], Mutator())
        self.assertFalse(run['score']['checks']['numeric_grounding'])
        self.assertNotEqual(run['trace'][-1]['canonical']['metrics']['ssa_mean_reduction'], .98765)

    def test_exact_budget_can_still_finish(self):
        case = cases()[0]
        case.budget = 2
        self.assertTrue(run_case(case, FixedWorkflow())['score']['passed'])

    def test_live_adapter_protocol_with_mock_transport(self):
        # No external API call; verifies call-ID mapping and structured final parsing.
        case = cases()[0]
        captured = []
        def transport(body):
            captured.append(copy.deepcopy(body))
            step = len(captured)
            if step <= 2:
                output = [dict(type='function_call', call_id=f'provider_{step}',
                    name='get_model_info' if step == 1 else 'simulate_response',
                    arguments=json.dumps({} if step == 1 else case.scenario))]
            else:
                message = next(x for x in reversed(body['input']) if x.get('type') == 'function_call_output')
                observation = json.loads(message['output'])
                report = final('completed', True, ['call_1','call_2'], metrics=metrics(observation['result']))
                output = [dict(type='message', content=[dict(type='output_text',text=json.dumps(report))])]
            return dict(status='completed',output=output,usage=dict(input_tokens=10,output_tokens=5))
        agent = OpenAIPolicy('test-model', api_key='test-key', transport=transport)
        run = run_case(case, agent)
        self.assertTrue(run['score']['passed'], run)
        messages = captured[2]['input']
        self.assertEqual([m['call_id'] for m in messages if m.get('type')=='function_call_output'],
                         ['provider_1','provider_2'])
        self.assertEqual(agent.telemetry()['api_calls'], 3)
        self.assertFalse(captured[0]['store'])
        self.assertFalse(captured[0]['parallel_tool_calls'])
        self.assertNotIn('test-key', json.dumps(run))

    def test_live_provider_failure_is_not_a_success_or_secret_log(self):
        def broken(body):
            raise RuntimeError('private provider body test-key')
        agent = OpenAIPolicy('test-model', api_key='test-key', transport=broken)
        run = run_case(cases()[0], agent)
        self.assertFalse(run['score']['passed'])
        self.assertEqual(agent.telemetry()['api_calls'], 1)
        self.assertNotIn('test-key', json.dumps(run))
        self.assertEqual(run['runner_error'], 'RuntimeError')

    def test_api_attempt_limit_stops_before_another_request(self):
        calls = []
        def transport(body):
            calls.append(body)
            return dict(status='completed', output=[dict(type='function_call', call_id='p1',
                name='get_model_info', arguments='{}')], usage={})
        agent = OpenAIPolicy('test-model', api_key='test-key', transport=transport, max_api_calls=1)
        run = run_case(cases()[0], agent)
        self.assertEqual(len(calls), 1)
        self.assertEqual(run['runner_error_code'], 'api_call_budget')
        self.assertFalse(run['score']['passed'])

    def test_request_size_limit_prevents_transport(self):
        transport = unittest.mock.Mock()
        agent = OpenAIPolicy('test-model', api_key='test-key', transport=transport, max_request_bytes=10)
        run = run_case(cases()[0], agent)
        transport.assert_not_called()
        self.assertEqual(agent.telemetry()['api_calls'], 0)
        self.assertEqual(run['runner_error_code'], 'request_size_budget')

    def test_http_error_retains_status_without_private_body(self):
        error = urllib.error.HTTPError('https://api.openai.com/v1/responses', 401,
                                       'private-provider-message', {}, io.BytesIO(b'private-body'))
        agent = OpenAIPolicy('test-model', api_key='test-key')
        with patch('urllib.request.urlopen', side_effect=error):
            run = run_case(cases()[0], agent)
        self.assertEqual(run['runner_error_code'], 'provider_http_401')
        self.assertEqual(agent.telemetry()['completed_responses'], 0)
        self.assertNotIn('private', json.dumps(run))
        self.assertNotIn('test-key', json.dumps(run))

    def test_local_env_file_preserves_existing_environment(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'settings.env'
            path.write_text('OPENAI_API_KEY="test-file-key"\nOPENAI_MODEL=test-model\nOTHER=ignored\n')
            with patch.dict(os.environ, {'OPENAI_API_KEY':'existing-test-key'}, clear=True):
                load_env_file(path)
                self.assertEqual(os.environ['OPENAI_API_KEY'], 'existing-test-key')
                self.assertEqual(os.environ['OPENAI_MODEL'], 'test-model')
                self.assertNotIn('OTHER', os.environ)

    def test_cli_dry_run_selects_one_case_without_key_or_execution(self):
        output = io.StringIO()
        arguments = ['harness.run','--with-llm','--model','test-model','--case','case_01',
                     '--max-api-calls','4','--max-output-tokens','1500','--dry-run']
        with patch.dict(os.environ, {}, clear=True), patch('sys.argv', arguments), \
                patch('harness.run.run_case') as run, patch('harness.run.OpenAIPolicy') as agent, \
                contextlib.redirect_stdout(output):
            main()
        run.assert_not_called(); agent.assert_not_called()
        plan = json.loads(output.getvalue())
        self.assertEqual(plan['plan']['cases'], ['case_01'])
        self.assertEqual(plan['plan']['max_total_api_calls'], 4)
        self.assertEqual(plan['api_calls_made'], 0)
