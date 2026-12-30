"""One fixed-geometry embedded RHF point through official ASH/PySCF interface."""
from pathlib import Path
import os
import json,time
import numpy as np
import ash
ROOT=Path(os.environ.get("MAPK_QUANTUM_WORKDIR", Path(__file__).resolve().parents[2] / "data" / "quantum" / "sotorasib")).resolve()
data=np.load(ROOT/'prepared.npz')
ash.settings_ash.settings_dict['print_input']=False
start=time.perf_counter()
qm=ash.PySCFTheory(scf_type='RHF',basis='6-31g',densityfit=True,auxbasis='cc-pvdz-jkfit',
    numcores=1,memory=3000,conv_tol=1e-8,scf_maxiter=80,do_pop_analysis=False,
    noautostart=True,printlevel=1,label='ash77',write_chkfile_name=str(ROOT/'ash77.chk'))
energy=qm.run(current_coords=data['qm_coords'],qm_elems=data['qm_elements'].tolist(),
    current_MM_coords=data['pc_coords'],MMcharges=data['pc_charges'].tolist(),
    PC=True,Grad=False,charge=0,mult=1,numcores=1)
mf=qm.mf
converged=bool(mf.converged)
result=dict(scope='Fixed capped 77-atom candidate; finite charge-shifted environment; embedded electronic RHF energy only.',
    energy_hartree=float(energy),scf_converged=converged,qm_atoms=mf.mol.natm,qm_electrons=mf.mol.nelectron,
    ao_basis_functions=mf.mol.nao_nr(),basis='6-31g',density_fit_auxbasis='cc-pvdz-jkfit',
    qm_charge=mf.mol.charge,qm_spin=mf.mol.spin,mm_points=len(data['pc_charges']),
    background_present=bool(hasattr(mf,'mm_mol')),elapsed_s=time.perf_counter()-start,
    limits=['No geometry optimization or molecular dynamics.','No total MM or binding energy.',
            'Candidate region sensitivity and spin/reference stability not yet established.',
            'No 77-atom CASCI or VQE calculation yet.'])
(ROOT/'energy.json').write_text(json.dumps(result,indent=2)+'\n')
print('ENERGY_RESULT',json.dumps(result),flush=True)
if not converged:raise RuntimeError('ASH returned but SCF did not converge')
