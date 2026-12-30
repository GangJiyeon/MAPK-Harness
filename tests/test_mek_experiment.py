import copy
import json
import time
import unittest
import tempfile
from pathlib import Path
from unittest.mock import patch

from backend.main import app
from backend import mek_experiment as experiment
from backend.stochastic import run_stochastic
from harness.agent import ProviderError
from harness.mek_comparison import evaluate_comparison


def fake_response(action='fix_mek'):
    return dict(candidates=[dict(finishReason='STOP', content=dict(parts=[dict(text=json.dumps(dict(action=action)))]))], usageMetadata=dict(promptTokenCount=10,candidatesTokenCount=5))


class MekExperimentTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.baseline = run_stochastic(dict(ic50_nM=10, dose_nM=10, mek_scale=1, omega=.1,
            repeats=4, duration_min=5, seed=42, mek_min=.8, mek_max=1.2))
        cls.fixed_inputs = dict(cls.baseline['inputs'], mek_min=1, mek_max=1)
        cls.fixed = run_stochastic(cls.fixed_inputs)

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        root_patch = patch('backend.mek_experiment.ROOT', Path(folder.name))
        root_patch.start(); self.addCleanup(root_patch.stop)
        experiment._snapshots.clear(); experiment._plans.clear(); experiment._api_attempts.clear()
        self.token=experiment.register_baseline(self.baseline)
        self.env=patch.dict('os.environ',{'GEMINI_API_KEY':'mock-key', 'GEMINI_MODEL':'gemini-3.5-flash-lite'})
        self.env.start();self.addCleanup(self.env.stop)

    def plan(self):
        return experiment.request_plan(dict(baseline_id=self.token,question=experiment.QUESTION),transport=lambda body:fake_response())

    def test_proposal_does_not_compute_and_preserves_all_other_fields(self):
        with patch('backend.mek_experiment.run_stochastic') as sim:
            plan=self.plan()
        sim.assert_not_called()
        self.assertEqual(plan['inputs'], self.fixed_inputs)
        self.assertEqual(plan['usage']['api_calls'],1)

    def test_end_to_end_plan_apply_evaluation_and_private_report(self):
        plan=self.plan()
        response=experiment.apply_plan({'plan_id':plan['plan_id']})
        self.assertTrue(response['evaluation']['passed'],response['evaluation'])
        self.assertEqual(response['result']['response_comparison']['protein']['sd'],0)
        self.assertGreater(response['result']['response_comparison']['reaction']['sd'],0)
        self.assertNotIn('mock-key',json.dumps(response))

    def test_rejects_tampered_apply_payload_without_computation(self):
        plan=self.plan()
        with patch('backend.mek_experiment.run_stochastic') as sim:
            with self.assertRaises(ValueError):
                experiment.apply_plan(dict(plan_id=plan['plan_id'],duration_min=10))
        sim.assert_not_called()

    def test_unsupported_and_malformed_model_output_make_no_plan(self):
        request=dict(baseline_id=self.token,question='투여 농도를 바꿔 줘')
        result=experiment.request_plan(request,transport=lambda body:fake_response('unsupported'))
        self.assertEqual(result['status'],'unsupported')
        self.assertFalse(experiment._plans)
        bad=fake_response();bad['candidates'][0]['content']['parts'][0]['text']='{"action":"fix_mek","dose_nM":999}'
        with self.assertRaises(ProviderError):
            experiment.request_plan(request,transport=lambda body:bad)
        self.assertFalse(experiment._plans)

    def test_four_failure_modes_fail_independent_evaluation(self):
        mutations=[
            lambda x:x['inputs'].update(duration_min=10),
            lambda x:x['inputs'].update(dose_nM=11),
            lambda x:x['response_comparison']['reaction'].update(p10=100),
            lambda x:x['computation'].update(completed_repeats=1)]
        for mutate in mutations:
            corrupt=copy.deepcopy(self.fixed);mutate(corrupt)
            self.assertFalse(evaluate_comparison(experiment.summarize(self.baseline),self.fixed_inputs,corrupt)['passed'])

    def test_no_false_rejection_of_valid_comparison(self):
        self.assertTrue(evaluate_comparison(experiment.summarize(self.baseline),self.fixed_inputs,self.fixed)['passed'])

    def test_tampered_summaries_and_auc_reference_are_rejected(self):
        baseline = experiment.summarize(self.baseline)
        # These changes keep the samples, input contract and percentile ordering
        # intact. Previously they could pass despite contradicting the evidence.
        for field in ('mean', 'sd', 'p10', 'p90'):
            with self.subTest(field=field):
                corrupt = copy.deepcopy(self.fixed)
                corrupt['response_comparison']['reaction'][field] += -.01 if field == 'p10' else .01
                check = evaluate_comparison(baseline, self.fixed_inputs, corrupt)
                self.assertFalse(check['passed'])
                self.assertFalse(check['checks']['sample_statistics_consistent'])
        for field in ('ode_reduction', 'control_ode_auc'):
            with self.subTest(field=field):
                corrupt = copy.deepcopy(self.fixed)
                corrupt['response_comparison'][field] *= 2
                check = evaluate_comparison(baseline, self.fixed_inputs, corrupt)
                self.assertFalse(check['passed'])
                self.assertFalse(check['checks']['ode_reference_consistent'])

    def test_cellular_prediction_and_bridge_survive_followup_without_api(self):
        from backend.g12d import run_g12d
        from molbind.cellular import cellular_info
        with patch('backend.g12d.ROOT',experiment.ROOT):
            data=run_g12d(dict(smiles=cellular_info()['examples'][0]['smiles'],dose_nM=10,
                duration_min=5,repeats=4,omega=.1))
        token=experiment.register_baseline(data)
        proposal=experiment.request_plan(dict(baseline_id=token,question=experiment.QUESTION),transport=lambda body:fake_response())
        result=experiment.apply_plan({'plan_id':proposal['plan_id']})
        self.assertTrue(result['evaluation']['passed'])
        self.assertTrue(result['evaluation']['checks']['rf_bridge_preserved'])
        self.assertEqual(result['result']['activity_prediction'],data['activity_prediction'])
        self.assertEqual(result['result']['activity_bridge'],data['activity_bridge'])
        altered=copy.deepcopy(result['result']);altered['activity_bridge']['hill_slope']=2
        self.assertFalse(evaluate_comparison(result['baseline'],proposal['inputs'],altered)['passed'])

    def test_session_api_limit_stops_before_transport(self):
        now=time.monotonic()
        experiment._api_attempts[:]=[now]*experiment.API_WINDOW_LIMIT
        with patch('backend.mek_experiment.GeminiPolicy._post') as network:
            with self.assertRaises(ProviderError):self.plan()
        network.assert_not_called()

    def test_api_budget_recovers_once_the_window_passes(self):
        """A worn-out budget must not disable the feature until a restart."""
        stale=time.monotonic()-experiment.API_WINDOW_S-1
        experiment._api_attempts[:]=[stale]*experiment.API_WINDOW_LIMIT
        self.assertEqual(self.plan()['status'],'proposed')
        self.assertEqual(len(experiment._api_attempts),1)

    def test_failed_attempts_still_consume_the_window(self):
        def broken(body):raise ProviderError('provider_http_503')
        with self.assertRaises(ProviderError):
            experiment.request_plan(dict(baseline_id=self.token,question=experiment.QUESTION),
                                    transport=broken)
        self.assertEqual(len(experiment._api_attempts),1)

    def test_invalid_or_expired_baseline_prevents_api(self):
        with patch('backend.mek_experiment.GeminiPolicy._post') as network:
            with self.assertRaises(ValueError):
                experiment.request_plan(dict(baseline_id='missing',question='test'))
        network.assert_not_called()

    def test_api_returns_clear_provider_and_calculation_failures(self):
        client=app.test_client()
        with patch('backend.mek_experiment.request_plan',side_effect=ProviderError('provider_http_503')):
            r=client.post('/api/experiments/mek/plan',json={})
            self.assertEqual(r.status_code,503)
            self.assertEqual(r.json['code'],'provider_http_503')
        with patch('backend.mek_experiment.run_stochastic',side_effect=RuntimeError('event_budget')):
            plan=self.plan()
            r=client.post('/api/experiments/mek/apply',json={'plan_id':plan['plan_id']})
            self.assertEqual(r.status_code,422)
