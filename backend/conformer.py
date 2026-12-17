"""Generate one display-only conformer, independent of model G."""
from functools import lru_cache

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDistGeom, rdForceFieldHelpers as ff, rdMolTransforms

from molbind import parse


@lru_cache(maxsize=64)
def conformer(smiles):
    mol = parse(smiles)
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("여러 조각의 상대 위치를 정할 수 없어 2D만 표시합니다.")
    if mol.GetNumAtoms() > 150:
        raise ValueError("3D 보기에는 수소 추가 전 원자가 150개 이하인 구조를 사용해 주세요.")
    mol = Chem.AddHs(mol)
    opts = rdDistGeom.ETKDGv3()
    opts.randomSeed = 42
    opts.maxIterations = 40
    opts.timeout = 5
    if rdDistGeom.EmbedMolecule(mol, opts) < 0:
        opts.useRandomCoords = True
        if rdDistGeom.EmbedMolecule(mol, opts) < 0:
            raise ValueError("3D 좌표 생성에 실패했습니다. 2D 구조를 확인해 주세요.")
    method = "ETKDGv3"
    if ff.MMFFHasAllMoleculeParams(mol):
        status = ff.MMFFOptimizeMolecule(mol, maxIters=500)
        if status == 0:
            method += " · MMFF94"
        elif status > 0:
            method += " · MMFF94 미수렴"
    conf = mol.GetConformer()
    if mol.GetNumHeavyAtoms() >= 3:
        rdMolTransforms.CanonicalizeConformer(conf)
    xyz = conf.GetPositions()
    if not np.isfinite(xyz).all():
        raise ValueError("유효한 3D 좌표가 없습니다.")
    xyz -= xyz.mean(axis=0)
    return dict(method=method, xyz=xyz.round(5).tolist(),
                elements=[a.GetSymbol() for a in mol.GetAtoms()],
                bonds=[[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble()]
                       for b in mol.GetBonds()])
