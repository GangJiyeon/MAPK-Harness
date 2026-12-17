import unittest
from pathlib import Path

import pandas as pd
from assay_rules import classify, HOLD

ROOT = Path(__file__).resolve().parents[1] / "data"
OUT = ROOT / "processed/v2"


class AssayTests(unittest.TestCase):
    def test_vendor_not_endpoint(self):
        for vendor in ("PerkinElmer", "Perkin Elmer"):
            self.assertEqual(classify(None, f"TR-FRET binding assay, {vendor}"), "binding")
            self.assertEqual(classify(None, f"Nucleotide exchange, {vendor}"), "exchange")
        self.assertEqual(classify(None, "pERK in AGS cells"), "cellular")
        self.assertEqual(classify(None, "pERK1/2"), "cellular")

    @unittest.skipUnless((OUT / "dataset_biochem.csv").exists(), "Requires local v2")
    def test_snapshot(self):
        d = pd.read_csv(OUT / "g12d_assay_classified.csv", dtype=str)
        raw = pd.read_csv(ROOT / "raw/BindingDB_Assays.tsv", sep="\t", dtype=str,
                          on_bad_lines="skip")
        descriptions = raw.set_index(raw.ENTRYID + "_" + raw.ASSAYID).DESCRIPTION
        for k, group in d.groupby("ENTRYID_ASSAYID"):
            self.assertEqual(set(group.DESCRIPTION), {descriptions.loc[k]})
        self.assertEqual(d["BindingDB Reactant_set_id"].nunique(), 3881)
        self.assertEqual(len(d), 3881)
        b = d[d.ENTRYID_ASSAYID == "10844_2"]
        self.assertEqual(len(b), 675)
        self.assertTrue(b.DESCRIPTION.str.contains("TR-FRET displacement").all())
        self.assertEqual(set(b.assay_class), {"binding"})
        self.assertEqual(set(d[d.assay_class == "cellular"].ENTRYID_ASSAYID), {"11445_1"})
        bio = pd.read_csv(OUT / "dataset_biochem.csv")
        self.assertFalse(set(bio.ENTRYID_ASSAYID) & HOLD)
        self.assertEqual(bio.n.sum(), 1967)
        self.assertEqual(bio[bio.ENTRYID_ASSAYID == "10844_2"].n.sum(), 675)
        self.assertEqual(pd.read_csv(OUT / "dataset_mixed.csv").n.sum(), 2411)


if __name__ == "__main__":
    unittest.main()
