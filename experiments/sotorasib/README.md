# Sotorasib fixed-geometry molecular benchmark

This directory preserves the isolated experiment and its outputs. The web app
reads `backend/data/sotorasib.json`; ASH/PySCF are not runtime web dependencies.
The snapshot contains prepared coordinates, Amber connectivity, provenance and
saved numerical results. Its structure is not an optimized pose or electron-density map.

## Scope

A capped 77-atom candidate with finite point-charge embedding, neutral singlet
assumption, RHF/6-31g and cc-pvdz-jkfit density fitting. Bond-centered AVAS
selects S 3p and C 2p. CAS(12e,8o) classical and ideal VQE results agree; expansion
to CAS(12e,10o) changes the absolute electronic energy by 0.02635 Hartree.
Chemical accuracy and active-space sufficiency are not established. No binding
energy, reaction barrier, IC50, or MAPK parameter is derived. No ten-orbital VQE.

The 10-qubit VQE is a compact fixed-particle determinant encoding with 783
two-level rotations, simulated directly. It uses exact matrix expectation
values, without Pauli measurement, shot noise, hardware execution or elementary
gate compilation. It is a method benchmark, not an efficiency demonstration.

## Preserved inputs and outputs

- `results/`: original preparation, energy, AVAS selection and comparison JSON.
- `region-candidate.json`: original proposed-region manifest; its historical
  "proposed" status predates successful preparation and calculation.
- Scripts: original experiment logic, with working-directory path configuration
  adapted for preservation. The original `cas10_script_sha256` in the web
  snapshot identifies the pre-adaptation temporary script, not this copy.
- Local `data/quantum/sotorasib/`: checkpoint, prepared geometry/environment,
  AVAS orbitals and CAS10 integrals/vector. Excluded from Git; hashes in
  `results/local-artifact-hashes.json`. Existing files were copied from the
  executed temporary experiment; a fresh clone will not contain them.

## Reproduction environment

Use a separate Python 3.11 environment. Do not add these dependencies to the
Flask environment. Observed packages: NumPy 2.4.6, SciPy 1.17.1, h5py 3.16.0,
PySCF 2.15.0, OpenMM 8.6.1, geometric 1.1.1 and ASH at commit
`d670d4d899ad9bddc1ce6b0c21102b44a44eef46`.

Original prepared Amber inputs: repository
<https://github.com/QureGenAI-Biotech/qc-drug-design>, commit
`1f9e4253f8166872e42d242aeb410f9d672d183a`, files
`covalent_bond/QMMM/data/6oim_CYX_amber_success.prmtop` and matching `.inpcrd`.

Each script defaults to local `data/quantum/sotorasib/`. An absolute
`MAPK_QUANTUM_WORKDIR` overrides this. For a fresh preparation, put the region
manifest in that working directory and the pinned source checkout at
`WORKDIR/source/`. Run from the working directory to keep library log files local.

Preparation/calculation order: `prepare.py`, `calculate.py`, `select_active.py`,
`compare_active.py`, `compare_ten.py`. They produce intermediate files needed by
the following scripts. With preserved intermediates, the last two comparisons
can be rerun without original Amber inputs or ASH. They do not launch the web app.
The relocated scripts were syntax-checked during integration; the chemistry
results were generated in the original isolated environment, not rerun during
UI integration. No automatic benchmark regeneration on page requests.

The public snapshot is an intentionally fixed artifact; future scientific
changes require updating the raw result, snapshot, provenance and scope together.
See [scope decision](../../docs/adr/ADR-007-molecular-inspection-scope.md).
