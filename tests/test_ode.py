import unittest

import numpy as np

from backend.main import app
from backend.ode_model import TIME, simulate


class MapkTest(unittest.TestCase):
    def test_copasi_landmarks(self):
        pp = simulate()[-1]
        self.assertEqual(TIME[pp.argmax()], 420)
        np.testing.assert_allclose(pp[[0, 84, 720, -1]],
                                   [10, 298.76164, 284.81740, 296.56176], atol=.001)

    def test_conservation(self):
        for scale in (.5, 2.):
            y = simulate(1/11, scale)
            self.assertGreaterEqual(y.min(), 0.)
            np.testing.assert_allclose(y[:2].sum(axis=0), 100.)
            np.testing.assert_allclose(y[2:5].sum(axis=0), 300*scale)
            np.testing.assert_allclose(y[5:].sum(axis=0), 300.)

    def post(self, dose=0, ic=10, scale=1):
        return app.test_client().post('/api/simulate', json={
            'dose_nM': dose, 'ic50_nM': ic, 'mek_scale': scale})

    def test_control(self):
        result = self.post().get_json()
        self.assertEqual(result['control'], result['treated'])
        self.assertEqual(result['auc_reduction'], 0)

    def test_half_drive(self):
        result = self.post(10).get_json()
        self.assertEqual(result['drive'], .5)
        self.assertAlmostEqual(result['auc_reduction'], .153, places=3)

    def test_bounds(self):
        for args in [(-1,), (0, 0), (True,), (1, 1, 3), (None,)]:
            self.assertEqual(self.post(*args).status_code, 400)
