"""Restricted G12D binding-assay RF. Legacy pooled models are not used here."""
from functools import lru_cache

import joblib
import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem.Scaffolds import MurckoScaffold

from . import BASE, ROOT, key, parse, vector

DIRECTORY = ROOT / 'data/models/g12d-series'


@lru_cache(maxsize=1)
def load_series():
    data = joblib.load(DIRECTORY / 'model.joblib')
    meta = data['metadata']
    if (meta['target'] != 'KRAS G12D' or meta['assay'] != '10844_2'
            or data['rf'].n_features_in_ != 4102):
        raise ValueError('한정 계열 모델의 표적·실험·특징 버전을 확인해 주세요.')
    return data


def predict_series(smiles):
    mol = parse(smiles)
    data = load_series()
    canonical = Chem.MolToSmiles(mol)
    x = vector(mol)
    scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol)

    fingerprint = BASE.GetFingerprint(mol)
    fps = [DataStructs.CreateFromBinaryText(value) for value in data['fps']]
    similarity = max(DataStructs.BulkTanimotoSimilarity(fingerprint, fps))
    if canonical in data['oof']:
        similarity = data['oof'][canonical].get('nearest_similarity', similarity)

    # Every check runs; the collected reasons are reported in this order.
    reasons = []
    if len(Chem.GetMolFrags(mol)) != 1:
        reasons.append('multiple_fragments')
    if Chem.GetFormalCharge(mol) != 0:
        reasons.append('unsupported_charge_state')
    if scaffold != data['scaffold']:
        reasons.append('different_scaffold')
    if (np.any(x[-6:] < data['descriptor_min'] - 1e-6)
            or np.any(x[-6:] > data['descriptor_max'] + 1e-6)):
        reasons.append('outside_descriptor_envelope')
    if canonical in data['excluded_canonical']:
        reasons.append('unresolved_sample_composition')
    if key(x) in data['collision_keys'] or data['feature_structures'].get(key(x), set()) - {canonical}:
        reasons.append('ambiguous_feature_vector')

    common = dict(
        target='KRAS G12D', endpoint='biochemical_binding_IC50', model='G12D-series-RF-1',
        assay=data['metadata']['assay'], patent=data['metadata']['patent'],
        canonical_smiles=canonical, max_tanimoto=similarity,
        in_training=canonical in data['known'], in_domain=not reasons,
        domain_reasons=reasons, evaluation=data['metadata']['evaluation'],
        scope='One assay and exact generic Murcko scaffold; descriptor envelope is an engineering boundary, not calibrated confidence.')
    if reasons:
        return dict(**common, predicted_pIC50=None, ic50_nM=None, prediction_source='abstained')

    if canonical in data['oof']:
        value = data['oof'][canonical]['prediction']
        source = 'held_out_cross_validation'
        measured = data['oof'][canonical]['measured']
    else:
        value = float(data['rf'].predict(x[None, :])[0])
        source = 'full_series_model'
        measured = None
    return dict(**common, predicted_pIC50=value, ic50_nM=10**(9 - value),
                prediction_source=source, measured_pIC50=measured,
                provenance=data['metadata']['source_sha256'])


def series_info():
    d = load_series()
    return dict(metadata=d['metadata'], examples=d['examples'], scaffold=d['scaffold'])
