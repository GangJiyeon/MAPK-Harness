import math
import random
import unittest
from unittest.mock import patch

import numpy as np

from backend.main import app
from backend.ode_model import rates
from backend.stochastic import PAIRS, direct_ssa, integer_initial, propensities, run_stochastic


def payload(**changes):
    values = dict(dose_nM=10, ic50_nM=10, mek_scale=1, omega=.1,
                  repeats=4, seed=42, duration_min=5)
    values.update(changes)
    return values


class StochasticTest(unittest.TestCase):
    def test_propensity_drift_matches_existing_ode(self):
        for omega in (.1, 1, 10):
            for n in ([9, 1, 28, 1, 1, 28, 1, 1], [0, 100, 0, 0, 300, 0, 0, 300]):
                for drive in (0., .5, 1.):
                    drift = np.zeros(8)
                    a = propensities(n, omega, drive)
                    for value, (source, dest) in zip(a, PAIRS):
                        self.assertGreaterEqual(value, 0)
                        if n[source] == 0:
                            self.assertEqual(value, 0)
                        drift[source] -= value / omega
                        drift[dest] += value / omega
                    np.testing.assert_allclose(drift, rates(0, np.array(n) / omega, drive, 1.), atol=1e-12)

    def test_ssa_against_exact_two_state_distribution(self):
        # N independent A<->B molecules: B(t) is Binomial(N,p(t)).
        count, forward, reverse, end = 20, .3, .7, 2.
        samples = []
        for seed in range(800):
            states, _, area = direct_ssa([count, 0],
                lambda n: [forward * n[0], reverse * n[1]],
                [(0, 1), (1, 0)], np.array([0., 1., end]), random.Random(seed), 1000)
            self.assertTrue(np.all(states.sum(axis=0) == count))
            self.assertTrue(np.all(states >= 0))
            self.assertTrue(0 <= area <= count * end)
            samples.append(states[1, -1])
        p = forward / (forward + reverse) * (1 - math.exp(-(forward + reverse) * end))
        mean, variance = count * p, count * p * (1 - p)
        self.assertLess(abs(np.mean(samples) - mean), 5 * math.sqrt(variance / len(samples)))
        self.assertLess(abs(np.var(samples, ddof=1) - variance), .6)

    def test_zero_rates_and_piecewise_constant_observation(self):
        states, events, area = direct_ssa([3, 2], lambda n: [0, 0], [(0, 1), (1, 0)],
                                        np.array([0., 2., 5.]), random.Random(1), 0)
        np.testing.assert_array_equal(states, [[3, 3, 3], [2, 2, 2]])
        self.assertEqual((events, area), (0, 10))
        class FixedRng:
            def expovariate(self, total): return 2.
            def random(self): return .5
        states, events, area = direct_ssa([1, 0], lambda n: [n[0]], [(0, 1)],
                                        np.array([0., 1., 2., 3.]), FixedRng(), 1)
        np.testing.assert_array_equal(states[1], [0, 0, 1, 1])
        self.assertEqual((events, area), (1, 1))

    def test_rounding_reproducibility_and_summary(self):
        n = integer_initial(.13, .77)
        self.assertEqual(n[:2].sum(), 13)
        self.assertEqual(n[2:5].sum(), math.floor(300 * .77 * .13 + .5))
        result = run_stochastic(payload(omega=.13, mek_scale=.77))
        repeat = run_stochastic(payload(omega=.13, mek_scale=.77))
        self.assertEqual(result['trajectories'], repeat['trajectories'])
        self.assertEqual(result['ssa'], repeat['ssa'])
        self.assertEqual(len({r['seed'] for r in result['trajectories']}), 4)
        self.assertTrue(all(isinstance(r['seed'], str) and r['seed'].isdigit()
                            for r in result['trajectories']))
        np.testing.assert_allclose(result['effective_initial_nM'], n / .13)
        np.testing.assert_allclose(result['ssa']['mean'],
            np.mean([r['values'] for r in result['trajectories']], axis=0), atol=1e-5)
        self.assertGreater(result['computation']['events'], 0)
        self.assertEqual(result['computation']['completed_repeats'], 4)
        self.assertTrue(all(r['values'][0] == round(n[-1] / .13, 5) for r in result['trajectories']))

    def test_api_limits_and_model_independence(self):
        client = app.test_client()
        with patch('backend.main.load', side_effect=RuntimeError('RF unavailable')):
            self.assertEqual(client.get('/stochastic').status_code, 200)
            self.assertEqual(client.post('/api/stochastic', json=payload()).status_code, 200)
        for change in [dict(repeats=True), dict(repeats=51), dict(repeats=1), dict(seed=-1),
                       dict(seed=1.5), dict(omega=0), dict(omega=11), dict(omega=float('nan')),
                       dict(duration_min=0), dict(duration_min=121), dict(ic50_nM=0),
                       dict(dose_nM=float('inf')), dict(mek_scale=3)]:
            with self.subTest(change=change):
                self.assertEqual(client.post('/api/stochastic', json=payload(**change)).status_code, 400)
        self.assertEqual(client.post('/api/stochastic', json=[]).status_code, 400)
        with patch('backend.stochastic.MAX_EVENTS', 1):
            response = client.post('/api/stochastic', json=payload())
            self.assertEqual(response.status_code, 422)
            self.assertIn('error', response.get_json())
            self.assertNotIn('trajectories', response.get_json())

    def test_current_input_comparison_and_provenance(self):
        r = run_stochastic(payload(mek_min=1, mek_max=1, label='scenario', source='assumed',
                                   activity_kind='binding'))
        c = r['response_comparison']
        self.assertEqual(c['protein']['sd'], 0.)
        self.assertEqual(r['inputs']['label'], 'scenario')
        self.assertEqual(len(c['protein']['groups']), 8)
        for group in c['protein']['groups']:
            for condition in ('control', 'treated'):
                self.assertEqual(len(group[condition]['erk_pp']), len(r['visual_time_s']))
                self.assertTrue(all(0 <= v <= 300.00001 for v in group[condition]['erk_pp']))
                self.assertTrue(all(0 <= v <= group['mek_total_nM'] + .00001 for v in group[condition]['mek_pp']))
        reductions = [1 - t['sampled_auc'] / c['control_ode_auc'] for t in r['trajectories']]
        np.testing.assert_allclose(c['reaction']['values'], reductions)
        self.assertAlmostEqual(c['reaction']['sd'], np.std(reductions, ddof=1))
        self.assertAlmostEqual(c['ode_reduction'], 1 - r['ode']['auc'] / c['control_ode_auc'])
        z = run_stochastic(payload(dose_nM=0))['response_comparison']
        self.assertEqual(z['ode_reduction'], 0.)
        self.assertTrue(all(g['reduction'] == 0 for g in z['protein']['groups']))
        self.assertTrue(all(g['control'] == g['treated'] for g in z['protein']['groups']))
        client = app.test_client()
        for change in [dict(mek_min=1.1), dict(mek_max=.9), dict(mek_min=float('nan')),
                       dict(label=123), dict(source='a'*301), dict(activity_kind='invalid')]:
            with self.subTest(change=change):
                self.assertEqual(client.post('/api/stochastic',json=payload(**change)).status_code,400)
