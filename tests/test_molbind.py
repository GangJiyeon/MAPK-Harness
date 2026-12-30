import unittest
import pandas as pd
from backend.main import app
from molbind import ROOT, predict, load
from tests.artifacts import requires_pooled_model


@requires_pooled_model
class TestG(unittest.TestCase):
    def test_smiles(self):
        self.assertEqual(predict('CCO'), predict('OCC'))
        self.assertFalse(predict('CCO')['in_training'])
        with self.assertRaises(ValueError):
            predict('CCO typo')

    def test_pairs(self):
        audit = pd.read_csv(ROOT / 'study/01-stereo-audit.csv')
        flagged = [predict(s)['stereo_collision'] for s in audit.smiles]
        self.assertEqual(sum(flagged), 8)
        a,b = [predict(s) for s in load()['examples'][1:]]
        self.assertEqual(a['predicted_pIC50'], b['predicted_pIC50'])

    def test_api(self):
        app.testing=True
        c=app.test_client()
        self.assertIn(b'data:image/png;base64',c.get('/archive/predict').data)
        for s in load()['examples'][1:]:
            self.assertIn('구분 한계', c.post('/archive/predict',data={'smiles':s}).text)
        self.assertEqual(c.post('/api/archive/predict',json={'smiles':'CCO'}).json,predict('CCO'))
        for s in ['',None,'C1CC','C'*2049]:
            self.assertEqual(c.post('/api/archive/predict',json={'smiles':s}).status_code,400)


if __name__=='__main__':
    unittest.main()
