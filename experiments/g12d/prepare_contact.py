"""Minimal contact model from 7RPZ, explicitly not a full ligand/protein calculation.

Retain ligand N05 and its directly bonded carbons, and Asp12 CB/CG/OD1/OD2.
Cap cut carbon valences with H. Model protonated amine + carboxylate, total0.
No fitted charges, force field, environmental embedding or geometry optimization.
"""
import json
from hashlib import sha256
from pathlib import Path
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

ROOT=Path(__file__).resolve().parents[2]
source=ROOT/'data/raw/g12d_structures/7RPZ.pdb'
rows=source.read_text().splitlines()
lig=[x for x in rows if x.startswith('HETATM') and x[17:20]=='6IC' and x[21]=='A' and x[16] in (' ','A')]
asp={x[12:16].strip():x for x in rows if x.startswith('ATOM') and x[17:20]=='ASP' and x[21]=='A' and int(x[22:26])==12 and x[16] in (' ','A')}
xyz=lambda s:tuple(float(s[a:b]) for a,b in [(30,38),(38,46),(46,54)])
raw=Chem.MolFromPDBBlock('\n'.join(lig)+'\nEND\n',sanitize=False,removeHs=False)
ref=next(x for x in json.loads((source.parent/'ligand-screen.json').read_text()) if x['pdb']=='7RPZ')
ligand=AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(ref['smiles']),raw)
n=next(a.GetIdx() for a in ligand.GetAtoms() if a.GetPDBResidueInfo().GetName().strip()=='N05')
selected=[n]+[a.GetIdx() for a in ligand.GetAtomWithIdx(n).GetNeighbors()]
assert len(selected)==3 and all(ligand.GetAtomWithIdx(i).GetSymbol()=='C' for i in selected[1:])
edit=Chem.RWMol();points=[];names=[]
for i in selected:
 a=Chem.Atom(ligand.GetAtomWithIdx(i).GetSymbol());a.SetFormalCharge(1 if i==n else 0)
 edit.AddAtom(a);points.append(tuple(ligand.GetConformer().GetAtomPosition(i)));names.append('6IC:'+ligand.GetAtomWithIdx(i).GetPDBResidueInfo().GetName().strip())
edit.AddBond(0,1,Chem.BondType.SINGLE);edit.AddBond(0,2,Chem.BondType.SINGLE)
for name in ['CB','CG','OD1','OD2']:
 a=Chem.Atom('O' if name.startswith('O') else 'C');a.SetFormalCharge(-1 if name=='OD2' else 0)
 edit.AddAtom(a);points.append(xyz(asp[name]));names.append('ASP12:'+name)
edit.AddBond(3,4,Chem.BondType.SINGLE);edit.AddBond(4,5,Chem.BondType.DOUBLE);edit.AddBond(4,6,Chem.BondType.SINGLE)
m=edit.GetMol();Chem.SanitizeMol(m);conf=Chem.Conformer(len(points))
for i,p in enumerate(points):conf.SetAtomPosition(i,p)
m.AddConformer(conf);m=Chem.AddHs(m,addCoords=True)
coords=np.array(m.GetConformer().GetPositions());elements=[a.GetSymbol() for a in m.GetAtoms()]
assert Chem.GetFormalCharge(m)==0 and len(Chem.GetMolFrags(m))==2
root=ROOT/'data/quantum/g12d';root.mkdir(parents=True,exist_ok=True)
xyztext=str(len(elements))+'\n7RPZ contact toy model; fixed caps; neutral singlet\n'+'\n'.join(e+' '+' '.join(f'{v:.10f}' for v in p) for e,p in zip(elements,coords))+'\n'
(root/'contact.xyz').write_text(xyztext)
manifest=dict(target='KRAS G12D',compound='MRTX1133',pdb='7RPZ',pdb_sha256=sha256(source.read_bytes()).hexdigest(),
    heavy_atom_labels=names,heavy_atoms=7,total_atoms=len(elements),charge=0,spin=0,
    assumed_protonation='Dimethylammonium-like capped ligand amine + Asp12 acetate-like carboxylate; not a measured protonation state.',
    source_contact_distance_angstrom=float(np.linalg.norm(np.array(points[0])-np.array(points[5]))),
    hydrogen_method='RDKit AddHs(addCoords=True) on capped fragments. No geometry optimization.',
    quantum_region='Local capped amine/carboxylate contact model only. Entire ligand, protein and solvent excluded.',
    selected_series_scaffold_match=ref['matches_selected_series'],
    caveats=['Not binding energy, ligand affinity, IC50 or MAPK input.','No cluster size/protonation/environment convergence.','This contact model is a deliberately small methods feasibility test, not the former 77-atom model port.'])
(root/'contact-preparation.json').write_text(json.dumps(manifest,indent=2)+'\n')
print(json.dumps(manifest,indent=2))
