import unittest
from hashlib import sha256

from backend.main import app
from backend.metrics import comparison
from molbind import VERSION, MODEL, load
from tests.artifacts import requires_pooled_model


@requires_pooled_model
class TestVersion(unittest.TestCase):
    def test_artifact_matches_training_data(self):
        info = load()['metadata']
        self.assertEqual(info.get('version','v2'), VERSION)
        self.assertEqual(info['sha256'],sha256(MODEL.with_name('dataset_biochem.csv').read_bytes()).hexdigest())
        self.assertEqual(info['rows'], {'v2':1635,'v3':1659}[VERSION])
        self.assertEqual(info['width'],4102)

    def test_dashboard_and_api(self):
        client = app.test_client()
        stats = comparison()
        result = client.post('/api/archive/predict',json={'smiles':'CCO'}).get_json()
        self.assertEqual(result['data_version'],VERSION)
        page = client.get('/archive/predict').text
        self.assertIn(f"{VERSION} · 학습 {load()['metadata']['rows']:,}행",page)
        self.assertIn(f"평균 R² {stats[10][0]['R2']:.3f}",page)
        self.assertEqual('특허 출처를 분리한' in page, VERSION == 'v3')
        for k in (10,33):
            self.assertEqual(len(stats[k]),2)
            for m in stats[k]:
                self.assertAlmostEqual(m['precision']*k,m['hits'])
                self.assertLessEqual(m['recall'],1)
                self.assertGreaterEqual(m['recall'],0)
