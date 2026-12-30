import unittest
from unittest.mock import patch
import numpy as np

from backend.main import app
from backend.ode_model import TIME
from backend.population import run_population


def payload(**changes):
    values = dict(dose_nM=10, ic50_nM=10, mek_scale=1, mek_min=.8, mek_max=1.2,
                  cells=3, seed=42, activity_kind='assumed', label='가상 약물', source='')
    values.update(changes)
    return values


class PopulationTest(unittest.TestCase):
    def test_paired_zero_dose_and_reproducibility(self):
        result = run_population(payload(dose_nM=0))
        self.assertEqual(result, run_population(payload(dose_nM=0)))
        self.assertEqual(result['control'], result['treated'])
        self.assertTrue(all(cell['auc_reduction'] == 0 for cell in result['cells']))

    def test_homogeneous_population_matches_single(self):
        result = run_population(payload(mek_min=1, mek_max=1))
        np.testing.assert_array_equal(result['control']['median'], result['single']['control']['values'])
        np.testing.assert_array_equal(result['treated']['median'], result['single']['treated']['values'])
        self.assertEqual(result['treated']['p10'], result['treated']['p90'])
        self.assertAlmostEqual(result['auc_reduction']['median'], result['single']['auc_reduction'])

    def test_pairing_sampling_and_percentiles(self):
        result = run_population(payload())
        zero = run_population(payload(dose_nM=0))
        self.assertEqual([c['mek_scale'] for c in result['cells']], [c['mek_scale'] for c in zero['cells']])
        for cell in result['cells']:
            self.assertTrue(240 <= cell['mek_total_nM'] <= 360)
            self.assertAlmostEqual(cell['auc_reduction'], 1-cell['treated_auc']/cell['control_auc'])
        self.assertEqual(len(result['time_s']), len(TIME))
        for band in [result['control'], result['treated']]:
            self.assertTrue(np.all(np.array(band['p10']) <= band['median']))
            self.assertTrue(np.all(np.array(band['median']) <= band['p90']))
        self.assertEqual(run_population(payload(seed=7))['inputs']['seed'], 7)
        self.assertNotEqual(result['cells'][0]['mek_scale'], run_population(payload(seed=7))['cells'][0]['mek_scale'])

    def test_api_validation_and_independent_page(self):
        client = app.test_client()
        with patch('backend.main.load', side_effect=RuntimeError('RF unavailable')):
            self.assertEqual(client.get('/simulation').status_code, 200)
        for change in [dict(cells=True), dict(cells=101), dict(seed=-1), dict(seed=1.5),
                       dict(dose_nM=float('nan')), dict(ic50_nM=10**400), dict(ic50_nM=0), dict(mek_min=1.5,mek_max=.8),
                       dict(activity_kind='unknown'), dict(source=123)]:
            with self.subTest(change=change):
                self.assertEqual(client.post('/api/population',json=payload(**change)).status_code,400)
        self.assertEqual(client.post('/api/population',json=[]).status_code,400)
        response = client.post('/api/population',json=payload(cells=1))
        self.assertEqual(response.status_code,200)
        result = response.get_json()
        self.assertEqual(len(result['cells']),1)
        visuals = result['visualization']
        self.assertEqual(visuals['time_s'], result['time_s'][::6])
        for condition in ['control', 'treated']:
            states = visuals['cells'][0][condition]
            self.assertEqual(len(states['mos_p']),len(visuals['time_s']))
            np.testing.assert_allclose(states['erk_pp'],result[condition]['median'][::6],atol=1e-5)
            self.assertTrue(np.all(np.array(states['mek_pp']) <= result['cells'][0]['mek_total_nM']+1e-5))


if __name__ == '__main__':
    unittest.main()
