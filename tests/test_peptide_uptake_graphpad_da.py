import csv
import tempfile
import unittest
from pathlib import Path

from peptide_uptake_graphpad_da import export_peptide_da, theoretical_max_d, D_MINUS_H_DA


class GraphPadDaTests(unittest.TestCase):
    def make_input(self, folder, name='input.csv'):
        path = Path(folder) / name
        with path.open('w', newline='') as handle:
            csv.writer(handle).writerows([
                [''] * 8 + ['0s', '60s', '60s', '600s', '600s', 'Full-D'],
                ['State', 'Protein', 'Start', 'End', 'Sequence', 'Search RT', 'Charge', 'Max D'] + ['#D'] * 6,
                ['Full', 'VP1', 1, 5, 'AAAAA', 1, 2, 3, 0, 1, 3, 4, 6, 3],
                ['Full', 'VP1', 1, 5, 'AAAAA', 1, 3, 3, 0, 3, 5, 6, 8, 3],
                ['Empty', 'VP1', 1, 5, 'AAAAA', 1, 2, 3, 0, .5, '', 2, 4, 3]])
        return path

    def test_da_conversion_charge_mean_missing_values_and_full_d(self):
        with tempfile.TemporaryDirectory() as folder:
            result = export_peptide_da([self.make_input(folder)], 'AAAAA', Path(folder)/'out')
            with result['paths']['replicates'].open(encoding='utf-8-sig') as handle:
                rows = list(csv.DictReader(handle))
            row = next(r for r in rows if float(r['Time (sec)']) == 60)
            self.assertAlmostEqual(float(row['Full N1']), 2*D_MINUS_H_DA, places=10)
            self.assertAlmostEqual(float(row['Full N2']), 4*D_MINUS_H_DA, places=10)
            self.assertEqual(row['Empty N2'], '')
            self.assertEqual(len(rows), 3)
            self.assertNotIn('Full-D', {r['Time (sec)'] for r in rows})
            full_mean = next(r for r in result['summary'] if r['series']=='Full' and r['time_s']==60)
            self.assertAlmostEqual(full_mean['mean'], 3*D_MINUS_H_DA)
            self.assertEqual(full_mean['n'], 2)
            with result['paths']['full_d'].open(encoding='utf-8-sig') as handle:
                self.assertEqual(len(list(csv.DictReader(handle))), 3)

    def test_separate_files_and_charges_never_overwrite(self):
        with tempfile.TemporaryDirectory() as folder:
            a = self.make_input(folder, 'a.csv')
            b = self.make_input(folder, 'b.csv')
            result = export_peptide_da([a,b], 'AAAAA', Path(folder)/'out', charge_handling='separate')
            self.assertEqual(len(result['series']), 6)
            self.assertEqual(len({r['series'] for r in result['series']}), 6)

    def test_dcount_charge_filter_and_zero_exclusion(self):
        with tempfile.TemporaryDirectory() as folder:
            result = export_peptide_da([self.make_input(folder)], 'AA AAA*', Path(folder)/'out',
                                       charge=2, output_unit='#D', include_zero=False)
            self.assertNotIn(0, {r['time_s'] for r in result['summary']})
            row = next(r for r in result['summary'] if r['series']=='Full' and r['time_s']==60)
            self.assertEqual(row['mean'], 2)

    def test_theoretical_max_exclusions_and_d_fraction(self):
        self.assertEqual(theoretical_max_d('PAPAP'), (2, 2.))
        self.assertEqual(theoretical_max_d('AAAAA', 2), (3, 3.))
        self.assertEqual(theoretical_max_d('AAAAA', 1, .9), (4, 3.6))
        with self.assertRaises(ValueError):
            theoretical_max_d('AAAAA', 0)

    def test_percent_matches_dcount_without_full_d_or_peak_scaling(self):
        with tempfile.TemporaryDirectory() as folder:
            path = self.make_input(folder)
            result = export_peptide_da([path], 'AAAAA', Path(folder)/'out', output_unit='percent-theoretical')
            full = next(r for r in result['summary'] if r['series']=='Full' and r['time_s']==60)
            self.assertEqual(result['theoretical_max_d'], 4)
            self.assertEqual(full['mean'], 75)
            self.assertAlmostEqual(full['sd'], 25 * 2 ** .5)
            late = next(r for r in result['summary'] if r['series']=='Full' and r['time_s']==600)
            self.assertEqual(late['mean'], 150)  # Do not clip >100%.
            fractional = export_peptide_da([path], 'AAAAA', Path(folder)/'out',
                                          output_unit='percent-theoretical', theoretical_d_fraction=.9)
            other = next(r for r in fractional['summary'] if r['series']=='Full' and r['time_s']==60)
            self.assertAlmostEqual(other['mean'], full['mean'] / .9)


if __name__ == '__main__':
    unittest.main()
