from pathlib import Path
import os
import json,time,math
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize
from pyscf import scf,qmmm,lib,mcscf,fci
from pyscf.scf import chkfile
R=Path(os.environ.get("MAPK_QUANTUM_WORKDIR", Path(__file__).resolve().parents[2] / "data" / "quantum" / "sotorasib")).resolve();start=time.perf_counter();lib.num_threads(1)
mol=chkfile.load_mol(str(R/'ash77.chk'));rec=chkfile.load(str(R/'ash77.chk'),'scf');d=np.load(R/'prepared.npz')
mf=qmmm.mm_charge(scf.RHF(mol).density_fit(auxbasis='cc-pvdz-jkfit'),d['pc_coords'],d['pc_charges'],unit='Angstrom')
mf.__dict__.update(rec);mf.converged=True;mf.verbose=0
records=[]
for threshold,ncas,ne in [(.3,7,12),(.2,8,12)]:
 c=np.load(R/f'avas_bond_centers_{threshold}.npy')
 cas=mcscf.CASCI(mf,ncas,ne);cas.verbose=0;cas.canonicalization=False
 cas.mo_coeff=c
 h1,core=cas.get_h1eff(c);h2=cas.get_h2eff(c)
 dim=math.comb(ncas,ne//2)**2
 addr,H=fci.direct_spin1.pspace(h1,h2,ncas,(ne//2,ne//2),np=dim)
 assert np.array_equal(addr,np.arange(dim))
 vals,vec=eigh(H,subset_by_index=[0,0]);target=float(vals[0]);exact=vec[:,0]
 ss,mult=fci.spin_op.spin_square(exact.reshape(math.isqrt(dim),-1),ncas,(ne//2,ne//2))
 # Independent Davidson FCI, not the dense diagonalizer used for the benchmark.
 fc=fci.direct_spin1.FCI(mol);fc.conv_tol=1e-11
 ef,ci=fc.kernel(h1,h2,ncas,(ne//2,ne//2))
 assert abs(ef-target)<1e-8
 entry=dict(threshold=threshold,active_electrons=ne,active_spatial_orbitals=ncas,frozen_doubly_occupied=(320-ne)//2,determinants=dim,compact_qubits=math.ceil(math.log2(dim)),spin_orbital_qubits=2*ncas,core_energy=float(core),casci_energy=float(target+core),independent_fci_error=float(abs(ef-target)),spin_squared=float(ss),hf_determinant_energy=float(H[0,0]+core))
 print('CLASSICAL',json.dumps(entry),flush=True)
 if threshold==.2:
  np.savez(R/'active-hamiltonian.npz',H=H,core=core,h1=h1,h2=h2)
  # Circuit: ordered two-level real rotations |0> <-> |j> in a
  # compact determinant encoding. Each is synthesizable using controlled
  # rotations and Gray-code permutations. No exact eigenvector used to initialize.
  # This deliberately expressive ansatz has dim-1 parameters; not a compact UCC ansatz.
  shift=float(H[0,0]);K=H-np.eye(dim)*shift
  def evaluate(theta):
   cs=np.cos(theta);sn=np.sin(theta)
   before=np.concatenate(([1.],np.cumprod(cs)[:-1]))
   psi=np.empty(dim);psi[0]=np.prod(cs);psi[1:]=before*sn
   kpsi=K@psi;cost=float(psi@kpsi)
   adj0=2*kpsi[0];grad=np.empty(dim-1)
   for j in range(dim-2,-1,-1):
    adjj=2*kpsi[j+1]
    grad[j]=before[j]*(-sn[j]*adj0+cs[j]*adjj)
    adj0=cs[j]*adj0+sn[j]*adjj
   return cost,grad
  rng=np.random.default_rng(9);t=rng.normal(0,.01,dim-1);cost,g=evaluate(t)
  for i in [0,10,dim-2]:
   dt=np.zeros(dim-1);dt[i]=1e-5
   fd=(evaluate(t+dt)[0]-evaluate(t-dt)[0])/2e-5
   assert abs(fd-g[i])<1e-7,(i,fd,g[i])
  runs=[]
  for seed in [42,43,44]:
   t=np.random.default_rng(seed).normal(0,.005,dim-1)
   opt=minimize(evaluate,t,jac=True,method='L-BFGS-B',options={'gtol':1e-9,'ftol':1e-15,'maxiter':3000,'maxls':40,'maxcor':30})
   ev=float(opt.fun+shift+core)
   run=dict(seed=seed,energy_hartree=ev,error_hartree=abs(ev-entry['casci_energy']),iterations=int(opt.nit),optimizer_success=bool(opt.success),gradient_max=float(np.max(np.abs(opt.jac))),message=str(opt.message))
   runs.append(run);print('VQE',json.dumps(run),flush=True)
  entry['vqe']=dict(method='Ideal statevector VQE, compact fixed-Nalpha/Nbeta determinant encoding, ordered two-level rotations',parameters=dim-1,logical_rotations=dim-1,reference_initialization='HF determinant with small seeded parameter perturbations; no exact-eigenvector initialization',gradient='analytic circuit reverse differentiation; finite differences checked',hardware_run=False,shots=False,pauli_measurements=False,runs=runs)
 records.append(entry)
(R/'active-comparison.json').write_text(json.dumps(dict(scope='Fixed capped embedded 77-atom candidate; AVAS bond-centered active spaces; CASCI orbitals not optimized',results=records,elapsed_s=time.perf_counter()-start,limitations=['No proof of active-space convergence or chemical accuracy.','No quantum advantage; dense classical Hamiltonian and exact expectation values used.','Two-level gates require nontrivial controlled-gate compilation; 10 qubits is logical register only.','Same fixed Nalpha/Nbeta sector, not explicit singlet-only encoding.','No binding energy, reaction barrier, IC50, or MAPK parameter derived.']),indent=2))
