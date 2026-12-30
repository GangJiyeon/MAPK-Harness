import copy
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from backend.main import app
from molbind.series import predict_series,series_info,load_series
from molbind.cellular import predict_cellular
from harness.g12d_pipeline import evaluate_pipeline


class RestrictedG12DTest(unittest.TestCase):
    def setUp(self):
        self.client=app.test_client()
        self.smiles=series_info()['examples'][0]['smiles']
        tmp=tempfile.TemporaryDirectory();self.addCleanup(tmp.cleanup)
        root=patch('backend.g12d.ROOT',Path(tmp.name));root.start();self.addCleanup(root.stop)

    def test_main_entry_and_target_are_unified(self):
        self.assertEqual(self.client.get('/').status_code,302)
        text=self.client.get('/stochastic').text
        self.assertIn('data-mode="g12d"',text)
        self.assertNotIn('Sotorasib',text)
        self.assertNotIn('openActivityTool',text)
        self.assertIn('84개',text)
        self.assertIn('기준 연결 가정: 농도 배율 1 · 기울기 1',text)

    def test_known_examples_use_held_out_values(self):
        result=predict_series(self.smiles)
        self.assertTrue(result['in_domain'])
        self.assertEqual(result['prediction_source'],'held_out_cross_validation')
        self.assertEqual(result['predicted_pIC50'],load_series()['oof'][result['canonical_smiles']]['prediction'])
        self.assertEqual(result['target'],'KRAS G12D')

    def test_outside_scaffold_has_no_numeric_prediction(self):
        result=predict_series('CCO')
        self.assertFalse(result['in_domain'])
        self.assertIsNone(result['ic50_nM'])
        with patch('backend.g12d.run_stochastic') as simulator:
            response=self.client.post('/api/g12d/experiment',json={'smiles':'CCO','dose_nM':10})
        self.assertEqual(response.status_code,422);simulator.assert_not_called()

    def test_known_unresolved_racemate_is_not_accepted(self):
        for smiles in load_series()['excluded_canonical']:
            result=predict_series(smiles)
            self.assertFalse(result['in_domain'])
            self.assertIn('unresolved_sample_composition',result['domain_reasons'])

    def test_rf_is_the_actual_simulation_input_and_harness_checks_it(self):
        response=self.client.post('/api/g12d/experiment',json=dict(smiles=self.smiles,dose_nM=10,
            duration_min=5,repeats=4,omega=.1))
        self.assertEqual(response.status_code,200,response.json)
        data=response.json
        self.assertEqual(data['inputs']['ic50_nM'],data['activity_prediction']['cellular_ic50_nM'])
        self.assertEqual(data['activity_prediction']['endpoint'],'cellular_pERK_IC50')
        self.assertEqual(data['activity_bridge']['status'],'assumed_not_calibrated')
        self.assertAlmostEqual(data['drive'],data['inputs']['ic50_nM']/(data['inputs']['ic50_nM']+10))
        self.assertTrue(data['pipeline_evaluation']['passed'])
        self.assertEqual(data['inputs']['activity_kind'],'assumed')
        altered=copy.deepcopy(data);altered['inputs']['ic50_nM']*=2
        self.assertFalse(evaluate_pipeline(data['activity_prediction'],10,altered)['passed'])
        self.assertIn('experiment_id',data)

    def test_harness_rejects_wrong_endpoint_context_or_undeclared_bridge(self):
        response=self.client.post('/api/g12d/experiment',json=dict(smiles=self.smiles,dose_nM=10,
            duration_min=5,repeats=2,omega=.1))
        good=response.json
        for field,value in [('endpoint','biochemical_binding_IC50'),('cell_line','another_cell'),('exposure_time_min',120)]:
            pred=copy.deepcopy(good['activity_prediction']);pred[field]=value
            self.assertFalse(evaluate_pipeline(pred,10,good)['passed'])
        for mutate in [lambda d:d.pop('activity_bridge'),
                       lambda d:d['activity_bridge'].update(concentration_multiplier=2),
                       lambda d:d['activity_bridge'].update(hill_slope=2),
                       lambda d:d['activity_bridge'].update(status='validated'),
                       lambda d:d.update(drive=.5)]:
            altered=copy.deepcopy(good);mutate(altered)
            self.assertFalse(evaluate_pipeline(good['activity_prediction'],10,altered)['passed'])

    def test_archived_binding_api_is_preserved_and_client_cannot_choose_bridge(self):
        response=self.client.post('/api/archive/series/predict',json={'smiles':self.smiles})
        self.assertEqual(response.status_code,200)
        self.assertEqual(response.json['endpoint'],'biochemical_binding_IC50')
        for field in ('concentration_multiplier','hill_slope','activity_bridge'):
            response=self.client.post('/api/g12d/experiment',json=dict(smiles=self.smiles,dose_nM=10,**{field:2}))
            self.assertEqual(response.status_code,400)

    def test_client_cannot_supply_arbitrary_activity(self):
        response=self.client.post('/api/g12d/experiment',json=dict(smiles=self.smiles,dose_nM=10,ic50_nM=.001))
        self.assertEqual(response.status_code,400)

    def test_prediction_api_and_structure_endpoint(self):
        self.assertEqual(self.client.post('/api/predict',json={'smiles':'CCO'}).status_code,422)
        r=self.client.post('/api/g12d/structure',json={'smiles':self.smiles})
        self.assertEqual(r.status_code,200);self.assertIn('image/svg+xml',r.content_type)

    def test_mrtx_reference_must_pass_the_same_rules(self):
        examples=[x for x in series_info()['examples'] if x['label'].startswith('MRTX')]
        self.assertEqual(len(examples),1)
        result=predict_series(examples[0]['smiles'])
        self.assertTrue(result['in_domain'])
        self.assertEqual(result['prediction_source'],'full_series_model')
