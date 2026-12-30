"""Skip guards for tests that need artifacts excluded from Git.

The two served RF models are tracked, so their tests always run. The
preserved pooled v3 model and its audited dataset stay local, because
data/processed/ is excluded as a whole. Tests covering the /archive/predict
route therefore skip in a clean checkout instead of failing, and name what is
missing so a skip is never mistaken for a pass.
"""
import unittest

from molbind import MODEL

POOLED_ARTIFACTS = (MODEL, MODEL.with_name('dataset_biochem.csv'))


def _missing(paths):
    return [path for path in paths if not path.exists()]


def _reason(paths, rebuild):
    names = ', '.join(str(path) for path in _missing(paths))
    return f'Local artifact(s) not present: {names}. Rebuild with {rebuild}.'


requires_pooled_model = unittest.skipIf(
    _missing(POOLED_ARTIFACTS),
    _reason(POOLED_ARTIFACTS, 'python -m molbind.train (see study/11-source-audit.md)'))
