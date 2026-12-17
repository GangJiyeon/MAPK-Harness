import csv
import unittest
from pathlib import Path

import numpy as np
from rdkit import Chem

from molecular_features import fingerprint

DATA = Path(__file__).resolve().parents[1] / "data/processed/dataset_biochem.csv"


class FeatureTest(unittest.TestCase):
    def test_stereochemistry(self):
        a = fingerprint("C[C@H](O)F")
        self.assertEqual(a.shape, (2048,))
        self.assertEqual(a.dtype, np.uint8)
        self.assertFalse(np.array_equal(a, fingerprint("C[C@@H](O)F")))
        np.testing.assert_array_equal(a, fingerprint("F[C@@H](O)C"))

    @unittest.skipUnless(DATA.exists(), "Local biochem dataset required")
    def test_distinct_biochem_structures(self):
        structures = {}
        with DATA.open() as f:
            for row in csv.DictReader(f):
                smi = row["Ligand SMILES"]
                canonical = Chem.MolToSmiles(Chem.MolFromSmiles(smi))
                key = fingerprint(smi).tobytes()
                self.assertEqual(structures.setdefault(key, canonical), canonical)


if __name__ == "__main__":
    unittest.main()
