import unittest
from backend.main import app
from molbind.cellular import load_cellular,predict_cellular
from molbind.series import series_info


class CellularCandidateTests(unittest.TestCase):
    def test_model_target_and_context_are_explicit(self):
        m=load_cellular()['metadata']
        self.assertEqual(m['rows'],84)
        self.assertEqual(m['target'],'KRAS G12D')
        self.assertEqual(m['endpoint'],'cellular_pERK_IC50')
        self.assertEqual((m['cell_line'],m['exposure_time_min']),('AGS',180))
        self.assertEqual(m['status'],'candidate_not_connected_to_ode')

    def test_known_compound_uses_held_out_prediction_in_cellular_units(self):
        smiles=series_info()['examples'][0]['smiles']
        p=predict_cellular(smiles)
        self.assertTrue(p['in_domain'])
        self.assertEqual(p['prediction_source'],'held_out_cross_validation')
        self.assertAlmostEqual(p['cellular_ic50_nM'],10**(9-p['cellular_pic50']))
        self.assertFalse(p['simulation_compatible'])
        self.assertNotIn('ic50_nM',p)  # Do not masquerade as an upstream inhibition input.

    def test_unrelated_structure_is_rejected_without_numeric_value(self):
        p=predict_cellular('CCO')
        self.assertFalse(p['in_domain'])
        self.assertIsNone(p['cellular_ic50_nM'])
        self.assertIn('different_scaffold',p['domain_reasons'])

    def test_serving_predictor_uses_cellular_endpoint_without_silent_upstream_alias(self):
        smiles=series_info()['examples'][0]['smiles']
        response=app.test_client().post('/api/predict',json={'smiles':smiles})
        self.assertEqual(response.status_code,200)
        self.assertEqual(response.json['endpoint'],'cellular_pERK_IC50')
        self.assertIn('cellular_ic50_nM',response.json)
        self.assertNotIn('ic50_nM',response.json)
        self.assertFalse(response.json['simulation_compatible'])

    def test_cellular_value_cannot_be_injected_into_the_simulator(self):
        smiles=series_info()['examples'][0]['smiles']
        response=app.test_client().post('/api/g12d/experiment',json={'smiles':smiles,'dose_nM':10,'cellular_ic50_nM':123})
        self.assertEqual(response.status_code,400)
