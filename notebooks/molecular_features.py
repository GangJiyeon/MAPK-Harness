"""Shared RF features for preprocessing and training."""
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator

_GENERATOR = rdFingerprintGenerator.GetMorganGenerator(
    # Radius 2 still merges six stereoisomer pairs in the biochem dataset.
    radius=4, fpSize=2048, includeChirality=True
)


def fingerprint(smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    return _GENERATOR.GetFingerprintAsNumPy(mol).astype(np.uint8, copy=False)
