"""Isolated CAS(12e,10o) classical expansion; original project untouched."""
from pathlib import Path
import os
import json,time,math
import numpy as np
from pyscf import scf,qmmm,lib,mcscf,fci
from pyscf.scf import chkfile
R=Path(os.environ.get("MAPK_QUANTUM_WORKDIR", Path(__file__).resolve().parents[2] / "data" / "quantum" / "sotorasib")).resolve();start=time.perf_counter();lib.num_threads(1)
mol=chkfile.load_mol(str(R/'ash77.chk'));rec=chkfile.load(str(R/'ash77.chk'),'scf');d=np.load(R/'prepared.npz')
mf=qmmm.mm_charge(scf.RHF(mol).density_fit(auxbasis='cc-pvdz-jkfit'),d['pc_coords'],d['pc_charges'],unit='Angstrom')
mf.__dict__.update(rec);mf.converged=True;mf.verbose=0
c10=np.load(R/'avas_bond_centers_0.1.npy');c8=np.load(R/'avas_bond_centers_0.2.npy')
ncore=154;ncas=10;ne=(6,6)
S=mf.get_ovlp();T=c10[:,ncore:ncore+10].T@S@c8[:,ncore:ncore+8]
sv=np.linalg.svd(T,compute_uv=False)
assert np.max(np.abs(sv-1))<1e-8,sv
core_sv=np.linalg.svd(c10[:,:ncore].T@S@c8[:,:ncore],compute_uv=False)
assert np.max(np.abs(core_sv-1))<1e-8
print('SUBSPACE_CHECK',sv.tolist(),flush=True)
cas=mcscf.CASCI(mf,ncas,ne);cas.verbose=0;cas.canonicalization=False;cas.mo_coeff=c10
print('BUILD_INTEGRALS',flush=True)
h1,core=cas.get_h1eff(c10);h2=cas.get_h2eff(c10)
np.savez(R/'cas10-integrals.npz',h1=h1,h2=h2,core=core)
print('INTEGRALS_READY',time.perf_counter()-start,flush=True)
solver=fci.direct_spin1.FCI(mol);solver.verbose=4;solver.conv_tol=1e-11;solver.max_cycle=150;solver.max_space=30;solver.max_memory=2500
energy,ci=solver.kernel(h1,h2,ncas,ne)
assert solver.converged,'Davidson not converged'
effective=fci.direct_spin1.absorb_h1e(h1,h2,ncas,ne,.5)
res=fci.direct_spin1.contract_2e(effective,ci,ncas,ne)-energy*ci
resnorm=float(np.linalg.norm(res))
assert resnorm<1e-6,resnorm
ss,mult=fci.spin_op.spin_square(ci,ncas,ne)
dm=solver.make_rdm1(ci,ncas,ne);no=np.linalg.eigvalsh(dm)[::-1]
extra_pop=float(np.trace(dm@(np.eye(10)-T@T.T)))
old=json.loads((R/'active-comparison.json').read_text())['results'];e7=old[0]['casci_energy'];e8=old[1]['casci_energy'];total=float(energy+core)
record=dict(scope='Same 77-atom fixed embedded region; expansion only of bond-centered AVAS virtual space; no orbital optimization',active_electrons=12,active_spatial_orbitals=10,avas_threshold=.1,frozen_doubly_occupied=ncore,determinants=math.comb(10,6)**2,solver='matrix-free Davidson FCI in CASCI, fixed Nalpha=Nbeta=6',converged=bool(solver.converged),residual_norm_hartree=resnorm,spin_squared=float(ss),casci_energy_hartree=total,cas8_energy_hartree=e8,cas7_energy_hartree=e7,delta_8_to_10_hartree=total-e8,delta_8_to_10_kcal_mol=(total-e8)*627.509474,delta_7_to_8_hartree=e8-e7,natural_occupations=no.tolist(),new_virtual_subspace_electron_population=extra_pop,cas8_in_cas10_overlap_singular_values=sv.tolist(),same_frozen_core_max_subspace_error=float(np.max(np.abs(core_sv-1))),norm=float(np.linalg.norm(ci)),elapsed_s=time.perf_counter()-start,limits=['Two added virtual orbitals only; other valence AO targets and occupied space unchanged.','No proof of active-space convergence or chemical accuracy.','Absolute electronic energy differences are not binding or reaction energies.','No ten-orbital VQE or project integration requested or performed.'])
np.save(R/'cas10-ci.npy',ci)
(R/'cas10-comparison.json').write_text(json.dumps(record,indent=2)+'\n')
print('RESULT',json.dumps(record),flush=True)
