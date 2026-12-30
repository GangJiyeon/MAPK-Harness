"""Classical CASCI vs ideal compact-statevector VQE on a local G12D contact model.
No chemistry claim is inferred from agreement inside the selected active space.
"""
import json,math,time
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize
from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector
from pyscf import gto,scf,mcscf,fci,lib

ROOT=Path(__file__).resolve().parents[2];work=ROOT/'data/quantum/g12d';lib.num_threads(1);start=time.perf_counter()
lines=(work/'contact.xyz').read_text().splitlines();geometry='\n'.join(lines[2:])
mol=gto.M(atom=geometry,basis='6-31+g*',charge=0,spin=0,unit='Angstrom',verbose=0)
mf=scf.RHF(mol).density_fit();mf.conv_tol=1e-10;mf.max_cycle=100
mf.kernel()
if not mf.converged:raise RuntimeError('SCF not converged')
records=[]
for ncas,ne in [(2,2),(4,4)]:
 cas=mcscf.CASCI(mf,ncas,ne);cas.verbose=0
 h1,core=cas.get_h1eff();h2=cas.get_h2eff();dim=math.comb(ncas,ne//2)**2
 addr,H=fci.direct_spin1.pspace(h1,h2,ncas,(ne//2,ne//2),np=dim)
 assert np.array_equal(addr,np.arange(dim))
 values,vec=eigh(H,subset_by_index=[0,0]);target=float(values[0]);shift=float(H[0,0]);K=H-np.eye(dim)*shift
 solver=fci.direct_spin1.FCI(mol);solver.conv_tol=1e-11;independent,_=solver.kernel(h1,h2,ncas,(ne//2,ne//2))
 assert abs(independent-target)<1e-8
 def evaluate(theta):
  cs=np.cos(theta);sn=np.sin(theta);before=np.concatenate(([1.],np.cumprod(cs)[:-1]))
  psi=np.empty(dim);psi[0]=np.prod(cs);psi[1:]=before*sn
  kpsi=K@psi;cost=float(psi@kpsi);adj=2*kpsi[0];grad=np.empty(dim-1)
  for j in range(dim-2,-1,-1):
   local=2*kpsi[j+1];grad[j]=before[j]*(-sn[j]*adj+cs[j]*local);adj=cs[j]*adj+sn[j]*local
  return cost,grad
 runs=[]
 for seed in [42,43,44]:
  theta=np.random.default_rng(seed).normal(0,.005,dim-1)
  opt=minimize(evaluate,theta,jac=True,method='L-BFGS-B',options=dict(gtol=1e-10,ftol=1e-15,maxiter=1500,maxls=40))
  energy=float(opt.fun+shift+core)
  qubits=math.ceil(math.log2(dim));circuit=QuantumCircuit(qubits)
  for j,angle in enumerate(opt.x,1):
   unitary=np.eye(2**qubits,dtype=complex);cs,sn=np.cos(angle),np.sin(angle)
   unitary[0,0]=unitary[j,j]=cs;unitary[0,j]=-sn;unitary[j,0]=sn
   circuit.unitary(unitary,range(qubits))
  state=Statevector.from_instruction(circuit).data
  circuit_energy=float(np.real(state[:dim].conj()@H@state[:dim])+core)
  assert abs(circuit_energy-energy)<1e-8
  assert np.linalg.norm(state[dim:])<1e-12
  runs.append(dict(seed=seed,energy_hartree=energy,error_hartree=abs(energy-float(target+core)),optimizer_success=bool(opt.success),iterations=int(opt.nit),qiskit_energy_hartree=circuit_energy,qiskit_check_error_hartree=abs(circuit_energy-energy)))
 record=dict(active_electrons=ne,spatial_orbitals=ncas,selection='Canonical frontier occupied/virtual orbitals around HOMO/LUMO; not AVAS or validated chemically sufficient space.',
             determinants=dim,compact_logical_qubits=math.ceil(math.log2(dim)),parameters=dim-1,classical_energy_hartree=float(target+core),independent_fci_error_hartree=abs(independent-target),vqe_runs=runs)
 records.append(record);print(json.dumps(record),flush=True)
result=dict(target='KRAS G12D',compound='MRTX1133',pdb='7RPZ',model='18-atom capped local amine/Asp12 contact, not full drug or protein',basis=mol.basis,
    scf_converged=mf.converged,reference_energy_hartree=mf.e_tot,electrons=mol.nelectron,atoms=mol.natm,ao_count=mol.nao_nr(),results=records,
    vqe_method='Ideal compact determinant-statevector two-level real rotations with exact dense matrix expectation and analytic gradient; no exact-vector initialization.',
    qiskit_statevector_verified=True,hardware=False,shots=False,pauli_measurements=False,drives_ic50=False,drives_mapk=False,
    elapsed_s=time.perf_counter()-start,
    limits=['Fixed capped geometry, assumed protonation, no environment or geometry optimization.','No chemical active-space/cluster convergence or reference stability claim.','Not a binding energy, affinity, IC50, inhibitor ranking or quantum advantage.','Gate decomposition and hardware resources not evaluated.'])
folder=ROOT/'experiments/g12d/results';folder.mkdir(exist_ok=True)
(folder/'contact-vqe.json').write_text(json.dumps(result,indent=2)+'\n')
print('DONE',result['elapsed_s'],flush=True)
