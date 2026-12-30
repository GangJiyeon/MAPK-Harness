import math
import unittest

from backend.main import app


class MolecularCaseTest(unittest.TestCase):
    def test_structure_and_results_share_a_fixed_case(self):
        response = app.test_client().get('/api/archive/molecular/sotorasib')
        self.assertEqual(response.status_code, 200)
        data = response.get_json()
        self.assertEqual(data['target'], 'KRAS G12C')
        structure = data['structure']
        self.assertEqual(len(structure['elements']), 77)
        self.assertEqual(len(structure['xyz']), 77)
        self.assertTrue(all(len(p) == 3 and all(map(math.isfinite, p)) for p in structure['xyz']))
        self.assertEqual([structure['elements'][i] for i in structure['bond_centers']], ['S', 'C'])
        self.assertTrue(any(set(b[:2]) == set(structure['bond_centers']) for b in structure['bonds']))
        self.assertTrue(all(0 <= i < 77 for bond in structure['bonds'] for i in bond[:2]))
        energies = {row['orbitals']: row['energy_hartree'] for row in data['classical']}
        self.assertAlmostEqual(energies[10] - energies[8], data['expansion']['delta_hartree'], places=10)
        self.assertTrue(all(abs(run['energy_hartree'] - energies[8]) < 1e-10 for run in data['vqe']['runs']))
        for flag in ('live_calculation', 'quantum_hardware', 'chemical_accuracy_established',
                     'active_space_converged', 'drives_mapk', 'ic50_from_energy'):
            self.assertFalse(data['scope'][flag])

    def test_main_page_is_g12d_and_does_not_reuse_g12c_results(self):
        response=app.test_client().get('/stochastic')
        self.assertEqual(response.status_code,200)
        text=response.get_data(as_text=True)
        self.assertNotIn('chooseSotorasib',text)
        self.assertNotIn('Sotorasib',text)
        self.assertIn('G12D',text)
        self.assertIn('id="g12dSmiles"',text)
        self.assertIn('18원자 근사',text)

    def test_g12d_quantum_snapshot_is_a_separate_local_model(self):
        from backend.molecular import g12d_contact_case
        data=g12d_contact_case();q=data['calculation']
        self.assertEqual(q['target'],'KRAS G12D')
        self.assertEqual(q['atoms'],18)
        self.assertFalse(q['drives_ic50']);self.assertFalse(q['drives_mapk'])
        self.assertTrue(q['qiskit_statevector_verified'])
        for result in q['results']:
            for run in result['vqe_runs']:
                self.assertLess(run['error_hartree'],1e-8)
                self.assertLess(run['qiskit_check_error_hartree'],1e-8)
