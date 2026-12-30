"""AGS3h cellular pERK IC50 prediction; upstream use requires an explicit bridge."""
from functools import lru_cache

import joblib
import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem.Scaffolds import MurckoScaffold

from . import ROOT, BASE, parse, vector, key

DIRECTORY = ROOT / 'data/models/g12d-cellular-series'


@lru_cache(maxsize=1)
def load_cellular():
    model = joblib.load(DIRECTORY / 'model.joblib')
    meta = model['metadata']
    if (meta['target'] != 'KRAS G12D' or meta['endpoint'] != 'cellular_pERK_IC50'
            or meta['cell_line'] != 'AGS' or meta['exposure_time_min'] != 180):
        raise ValueError('세포 모델의 표적·종점·시간을 확인해 주세요.')
    return model


def predict_cellular(smiles):
    mol = parse(smiles)
    data = load_cellular()
    x = vector(mol)
    canonical = Chem.MolToSmiles(mol)

    # Every check runs; the collected reasons are reported in this order.
    reasons = []
    if len(Chem.GetMolFrags(mol)) != 1:
        reasons.append('multiple_fragments')
    if Chem.GetFormalCharge(mol) != 0:
        reasons.append('unsupported_charge_state')
    if MurckoScaffold.MurckoScaffoldSmiles(mol=mol) != data['scaffold']:
        reasons.append('different_scaffold')
    if (np.any(x[-6:] < data['descriptor_min'] - 1e-6)
            or np.any(x[-6:] > data['descriptor_max'] + 1e-6)):
        reasons.append('outside_cellular_descriptor_envelope')
    if canonical in data['excluded_canonical']:
        reasons.append('unresolved_sample_composition')
    if data['feature_structures'].get(key(x), set()) - {canonical}:
        reasons.append('ambiguous_feature_vector')

    known = data['oof'].get(canonical)
    if known:
        similarity = known['nearest_similarity']
    else:
        fps = [DataStructs.CreateFromBinaryText(fp) for fp in data['fps']]
        similarity = max(DataStructs.BulkTanimotoSimilarity(BASE.GetFingerprint(mol), fps))

    report = dict(
        target='KRAS G12D', endpoint='cellular_pERK_IC50', cell_line='AGS',
        exposure_time_min=180, model='G12D-AGS3h-RF-1', canonical_smiles=canonical,
        in_domain=not reasons, domain_reasons=reasons, in_training=known is not None,
        max_tanimoto=similarity, simulation_compatible=False,
        scope='Same assay/scaffold candidate only; reported3h cellular IC50, not an upstream ODE input or full response curve.')
    if reasons:
        return dict(**report, cellular_pic50=None, cellular_ic50_nM=None,
                    prediction_source='abstained')

    p = known['prediction'] if known else float(data['rf'].predict(x[None, :])[0])
    return dict(**report, cellular_pic50=float(p), cellular_ic50_nM=10**(9 - p),
                prediction_source='held_out_cross_validation' if known else 'full_cellular_series_model',
                measured_cellular_pic50=known['measured'] if known else None)


def cellular_info():
    """Only examples supported by the cellular model; no fitting or relabeling."""
    from .series import series_info
    data = load_cellular()
    examples = [e for e in series_info()['examples'] if predict_cellular(e['smiles'])['in_domain']]
    if not examples:
        raise ValueError('지원하는 세포 RF 예시가 없습니다.')
    return dict(metadata=data['metadata'], examples=examples, scaffold=data['scaffold'],
                serving_status='main_with_assumed_bridge')
