from pathlib import Path
import os
import json,numpy as np
from pyscf import scf,lib,qmmm
from pyscf.scf import chkfile
from pyscf.mcscf import avas
R=Path(os.environ.get("MAPK_QUANTUM_WORKDIR", Path(__file__).resolve().parents[2] / "data" / "quantum" / "sotorasib")).resolve()
lib.num_threads(1)
mol=chkfile.load_mol(str(R/'ash77.chk'))
rec=chkfile.load(str(R/'ash77.chk'),'scf')
d=np.load(R/'prepared.npz')
mf=scf.RHF(mol).density_fit(auxbasis='cc-pvdz-jkfit')
mf=qmmm.mm_charge(mf,d['pc_coords'],d['pc_charges'],unit='Angstrom')
mf.__dict__.update(rec);mf.converged=True
mf.verbose=0
print('CHECKPOINT',mol.natm,mol.nelectron,mf.e_tot,flush=True)
results=[]
for name,labels in [('sulfur',['3 S 3p']),('bond_centers',['3 S 3p','4 C 2p'])]:
 for threshold in [.1,.2,.3]:
  obj=avas.AVAS(mf,labels,threshold=threshold,canonicalize=True);obj.verbose=0
  n,e,c=obj.kernel()
  entry=dict(name=name,labels=labels,threshold=threshold,ncas=n,nelecas=int(e),occ_weights=obj.occ_weights.tolist(),vir_weights=obj.vir_weights.tolist())
  results.append(entry)
  np.save(R/f'avas_{name}_{threshold}.npy',c)
  print(name,threshold,n,e,flush=True)
(R/'active-selection.json').write_text(json.dumps(results,indent=2))
