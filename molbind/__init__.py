"""Local KRAS G12D biochemical RF model G."""
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import os

import joblib
import numpy as np
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import Descriptors, Lipinski, rdMolDescriptors
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator

ROOT = Path(__file__).resolve().parents[1]
VERSION = os.getenv('MAPK_DATA_VERSION', 'v3')
if VERSION not in ('v2','v3'):
    raise ValueError("MAPK_DATA_VERSION must be v2 or v3")
MODEL = ROOT / 'data/processed' / VERSION / 'model_g.joblib'
BASE = GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
ON = GetMorganGenerator(radius=5, includeChirality=True)
OFF = GetMorganGenerator(radius=5, includeChirality=False)


def parse(smiles):
    if not isinstance(smiles, str) or not 0 < len(smiles.strip()) <= 2048:
        raise ValueError("SMILES 한 개를 2,048자 이내로 입력해 주세요.")
    opts = Chem.SmilesParserParams()
    opts.parseName = False
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles.strip(), opts)
    if mol is None or not mol.GetNumAtoms() or any(a.GetAtomicNum()==0 for a in mol.GetAtoms()):
        raise ValueError("분자 구조를 읽을 수 없어요. SMILES를 확인해 주세요.")
    return mol


def vector(m):
    stereo = np.zeros(2048, dtype=np.uint8)
    on = set(ON.GetSparseCountFingerprint(m).GetNonzeroElements())
    off = set(OFF.GetSparseCountFingerprint(m).GetNonzeroElements())
    for i in on - off:
        stereo[i % 2048] = 1
    props = [Descriptors.MolWt(m), Descriptors.MolLogP(m), rdMolDescriptors.CalcTPSA(m),
             Lipinski.NumHDonors(m), Lipinski.NumHAcceptors(m), Lipinski.NumRotatableBonds(m)]
    return np.concatenate([BASE.GetFingerprintAsNumPy(m), stereo, props]).astype(np.float32)


def key(x):
    return sha256(x.tobytes()).hexdigest()


@lru_cache(maxsize=1)
def load():
    bundle = joblib.load(MODEL)
    if bundle['metadata'].get('version', 'v2') != VERSION:
        raise ValueError('Data and model version mismatch')
    bundle['fps'] = [DataStructs.CreateFromBinaryText(b) for b in bundle['fps']]
    return bundle


def predict(smiles):
    m = parse(smiles)
    x = vector(m)
    data = load()
    canonical = Chem.MolToSmiles(m)
    matches = data['structures'].get(key(x), set())
    similarity = max(DataStructs.BulkTanimotoSimilarity(BASE.GetFingerprint(m), data['fps']))
    value = float(data['rf'].predict(x[None, :])[0])
    return dict(predicted_pIC50=value, ic50_nM=10**(9-value), canonical_smiles=canonical,
                max_tanimoto=similarity, in_training=canonical in data['known'],
                stereo_collision=bool(matches - {canonical}), model="G", data_version=VERSION)
