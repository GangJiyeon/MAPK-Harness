# G12D representative local contact benchmark

Representative: MRTX1133 bound to KRAS G12D, RCSB7RPZ. Its generic scaffold matches the restricted RF series. This calculation is auxiliary; electronic energies never become IC50 or signaling parameters.

`prepare_contact.py` uses the public PDB coordinates saved in `data/raw/g12d_structures/7RPZ.pdb` and the RCSB ligand descriptor screen. It retains ligand N05/C11/C12 and Asp12 CB/CG/OD1/OD2, caps cut carbon valences with H and assumes a protonated amine/carboxylate neutral singlet pair. The result is18 atoms, not the full ligand or protein. RDKit places H; no geometry optimization, environment or source protonation validation is claimed.

`contact_vqe.py` uses RHF/6-31+g*, canonical frontier CAS(2e,2o) and CAS(4e,4o), independent FCI, and an expressive compact determinant VQE. It starts with seeded small random angles, uses exact matrix expectations and analytic gradients, and independently checks the final state with a Qiskit circuit/statevector. CAS(4,4) uses36 determinants,6 logical qubits and35 two-level rotations. No native-gate compilation, hardware, shot noise or quantum advantage.

The2→4-orbital energy difference is small; this does not establish chemically sufficient orbitals, cluster size, protonation, reference stability or binding accuracy. Stored results are a methods feasibility test only.

## Reproduce in separate environments

Preparation uses the existing app RDKit environment:

```sh
.venv/bin/python experiments/g12d/screen_structures.py
.venv/bin/python experiments/g12d/prepare_contact.py
```

Electronic calculations use a separate Python3.11 environment, not the Flask environment:

```sh
python3.11 -m venv /private/tmp/mapk-g12d-quantum-env
/private/tmp/mapk-g12d-quantum-env/bin/python -m pip install -r experiments/g12d/requirements.txt
/private/tmp/mapk-g12d-quantum-env/bin/python experiments/g12d/contact_vqe.py
```

Observed versions are pinned in `requirements.txt`. Raw PDB and coordinate intermediates are local Git-ignored artifacts; the preparation manifest is also included in `backend/data/g12d-contact.json`. The app reads that snapshot without PySCF/Qiskit dependencies.

Sources: https://www.rcsb.org/structure/7RPZ · https://doi.org/10.1021/acs.jmedchem.1c01688 . No existing Sotorasib energy or QM region is re-used.
