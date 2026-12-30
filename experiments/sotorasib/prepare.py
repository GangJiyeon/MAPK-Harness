"""ASH boundary/charge preparation only; no original project/source modifications."""
from pathlib import Path
import os
import json
import time
import numpy as np
from openmm import app,unit
import ash

START=time.perf_counter()
HERE=Path(os.environ.get("MAPK_QUANTUM_WORKDIR", Path(__file__).resolve().parents[2] / "data" / "quantum" / "sotorasib")).resolve();ROOT=HERE
DATA=ROOT/'source/covalent_bond/QMMM/data'
ash.settings_ash.settings_dict['connectivity_code']='py'
ash.settings_ash.settings_dict['nonbondedMM_code']='py'
ash.settings_ash.settings_dict['print_input']=False
ash.settings_ash.settings_dict['print_exit_footer']=False
selected=json.loads((ROOT/'region-candidate.json').read_text())['real_qm_indices']
top=app.AmberPrmtopFile(str(DATA/'6oim_CYX_amber_success.prmtop'))
crd=app.AmberInpcrdFile(str(DATA/'6oim_CYX_amber_success.inpcrd'))
atoms=list(top.topology.atoms());coords=np.array(crd.positions.value_in_unit(unit.angstroms))
elements=[a.element.symbol for a in atoms]
frag=ash.Fragment(elems=elements,coords=coords,conncalc=False,printlevel=0,charge=0,mult=1)
mm=ash.OpenMMTheory(Amberfiles=True,amberprmtopfile=str(DATA/'6oim_CYX_amber_success.prmtop'),
    periodic=False,platform='CPU',numcores=1,autoconstraints=None,printlevel=0)
original_charges=np.array(mm.getatomcharges(),copy=True)
qm=ash.PySCFTheory(scf_type='RHF',basis='6-31g',densityfit=True,auxbasis='cc-pvdz-jkfit',
    numcores=1,memory=3000,conv_tol=1e-8,scf_maxiter=80,do_pop_analysis=False,
    noautostart=True,printlevel=1,label='ash77',write_chkfile_name=str(HERE/'ash77.chk'))
qmmm=ash.QMMMTheory(qm_theory=qm,mm_theory=mm,fragment=frag,qmatoms=selected,
    qm_charge=0,qm_mult=1,embedding='elstat',chargeboundary_method='shift',
    dipole_correction=True,TruncatedPC=False,printlevel=1,numcores=1)
boundaries={int(k):list(map(int,v)) for k,v in qmmm.boundaryatoms.items()}
assert boundaries=={186:[184]},boundaries
qmmm.runprep(coords)
links=qmmm.create_linkatoms(coords)
qcoords=np.append(coords[np.array(qmmm.qmatoms)],np.array(links),axis=0)
used_mm=coords[np.array(qmmm.mmatoms)]
qmmm.SetDipoleCharges(coords)
pcoords=np.append(used_mm,np.array(qmmm.dipole_coords),axis=0)
charges=np.array(qmmm.pointcharges)
qelems=list(qmmm.current_qmelems)
assert len(qcoords)==77 and len(qelems)==77
assert len(charges)==len(pcoords)
orig_mm_sum=float(original_charges[qmmm.mmatoms].sum())
charge_error=abs(float(charges.sum())-orig_mm_sum)
assert charge_error<1e-8
assert abs(np.linalg.norm(qcoords[-1]-coords[186])-1.09)<1e-8
# Verify ASH's boundary against the authoritative Amber topology.
actual_boundaries=[]
for a,b in top.topology.bonds():
    if (a.index in selected)!=(b.index in selected):
        actual_boundaries.append([a.index,b.index])
assert len(actual_boundaries)==1 and set(actual_boundaries[0])=={184,186}
z={'H':1,'C':6,'N':7,'O':8,'F':9,'S':16}
electron_count=sum(z[e] for e in qelems)
assert electron_count==320
manifest=dict(scope='Candidate fixed-geometry capped/charge-shifted electronic embedding only; chemical region convergence not established.',
    real_qm_atoms=76,qm_atoms_with_link=77,qm_charge=0,multiplicity=1,qm_electrons=electron_count,
    charge_basis='Neutral closed-shell model of the source neutral drug adduct capped across Cys CB-CA; provisional boundary model, not measured protonation.',
    boundaries=boundaries,amber_boundary_pairs=actual_boundaries,link_distance_angstrom=float(np.linalg.norm(qcoords[-1]-coords[186])),
    link_coordinates_angstrom=qcoords[-1].tolist(),boundary_charge_scheme='ASH charge shift + dipole correction, no PC truncation',
    real_mm_atoms=len(qmmm.mmatoms),extra_dipole_charges=len(qmmm.dipole_charges),pointcharge_count=len(charges),
    original_full_charge=float(original_charges.sum()),original_qm_partial_charge_sum=float(original_charges[selected].sum()),
    original_mm_partial_charge_sum=orig_mm_sum,prepared_pointcharge_sum=float(charges.sum()),
    field_charge_conservation_error=charge_error,
    note_charge='QM formal charge and Amber partial-charge partition are different. Partial QM charge sum is not an instruction to use fractional electron number.',
    qm_elements=qelems,elapsed_prepare_s=time.perf_counter()-START,
    method='ASH QMMMTheory.runprep and create_linkatoms; electronic energy will be calculated by its PySCFTheory interface.',
    total_mm_energy_requested=False,md_requested=False)
(HERE/'prepared.json').write_text(json.dumps(manifest,indent=2)+'\n')
np.savez(HERE/'prepared.npz',qm_coords=qcoords,qm_elements=np.array(qelems),pc_coords=pcoords,pc_charges=charges)
(HERE/'qm77.xyz').write_text('77\nASH generated link atom; fixed prepared coordinates\n'+'\n'.join(f'{e} '+ ' '.join(f'{v:.10f}' for v in xyz) for e,xyz in zip(qelems,qcoords))+'\n')
print('PREPARED',json.dumps(manifest),flush=True)
