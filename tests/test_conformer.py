import math
import unittest

from backend.main import app


class ConformerTest(unittest.TestCase):
    def test_ethanol(self):
        response = app.test_client().post('/api/conformer', json={'smiles': 'CCO'})
        self.assertEqual(response.status_code, 200)
        data = response.get_json()
        self.assertEqual(data['elements'].count('H'), 6)
        self.assertEqual(len(data['bonds']), 8)
        self.assertEqual(len(data['xyz']), 9)
        for point in data['xyz']:
            self.assertEqual(len(point), 3)
            self.assertTrue(all(map(math.isfinite, point)))
        self.assertTrue(any(abs(z) > 0.01 for x, y, z in data['xyz']))

    def test_unavailable_structure(self):
        for smiles in (None, 'C1', 'CC.O', 'C' * 151):
            with self.subTest(smiles=smiles):
                response = app.test_client().post('/api/conformer', json={'smiles': smiles})
                self.assertEqual(response.status_code, 400)
                self.assertIn('error', response.get_json())
