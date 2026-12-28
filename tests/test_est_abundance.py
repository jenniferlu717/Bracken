#!/usr/bin/env python3
#Tests for src/est_abundance.py
#Run with: python -m unittest discover tests
import os
import subprocess
import sys
import tempfile
import unittest

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)),
    '..', 'src', 'est_abundance.py')

#The phage has no phylum, class or genus of its own. The archaeal and bacterial
#taxa are listed before it. 100 reads are classified at the root.
REPORT = """\
100.00\t1300\t100\tR\t1\troot
61.54\t800\t0\tD\t2\t  Bacteria
61.54\t800\t0\tP\t1224\t    Proteobacteria
61.54\t800\t0\tC\t1236\t      Gammaproteobacteria
61.54\t800\t0\tG\t561\t        Escherichia
61.54\t800\t800\tS\t562\t          Escherichia coli
7.69\t100\t0\tD\t2157\t  Archaea
7.69\t100\t0\tP\t28889\t    Crenarchaeota
7.69\t100\t0\tC\t183924\t      Thermoprotei
7.69\t100\t0\tG\t2286\t        Saccharolobus
7.69\t100\t100\tS\t2287\t          Saccharolobus solfataricus
23.08\t300\t0\tD\t10239\t  Viruses
23.08\t300\t0\tO\t28883\t    Caudovirales
23.08\t300\t300\tS\t1969841\t      Proteus phage
"""

KMER_DISTR = """\
mapped_taxid\tgenome_taxids:kmers_mapped:total_genome_kmers
1\t562:100:1000 2287:100:1000 1969841:100:1000
562\t562:900:1000
2287\t2287:900:1000
1969841\t1969841:900:1000
"""

class TestEstAbundance(unittest.TestCase):
    def estimate(self, level, thresh=10):
        with tempfile.TemporaryDirectory() as tmp:
            paths = {}
            for name in ['report', 'distr', 'out', 'out_report']:
                paths[name] = os.path.join(tmp, name)
            with open(paths['report'], 'w') as o_file:
                o_file.write(REPORT)
            with open(paths['distr'], 'w') as o_file:
                o_file.write(KMER_DISTR)
            stdout = subprocess.check_output([sys.executable, SCRIPT,
                '-i', paths['report'], '-k', paths['distr'], '-o', paths['out'],
                '--out-report', paths['out_report'], '-l', level, '-t', str(thresh)],
                stderr=subprocess.STDOUT, universal_newlines=True)
            estimates = {}
            with open(paths['out']) as i_file:
                for line in i_file.readlines()[1:]:
                    vals = line.split('\t')
                    estimates[vals[0]] = int(vals[5])
            return estimates, stdout

    def test_all_ranks_present(self):
        estimates, _ = self.estimate('S')
        self.assertEqual(estimates, {'Escherichia coli': 866,
            'Saccharolobus solfataricus': 108, 'Proteus phage': 325})

    def test_missing_rank_is_not_taken_from_previous_taxon(self):
        for level, bacteria, archaea in [
                ('P', 'Proteobacteria', 'Crenarchaeota'),
                ('C', 'Gammaproteobacteria', 'Thermoprotei'),
                ('G', 'Escherichia', 'Saccharolobus')]:
            estimates, stdout = self.estimate(level)
            self.assertEqual(estimates, {bacteria: 866, archaea: 108})
            #300 phage reads and the phage's 25 of the 100 root reads
            self.assertRegex(stdout, r'Reads distributed: 75\n')
            self.assertRegex(stdout, r'Reads not distributed .*: 325\n')

    def test_previous_taxon_below_threshold(self):
        estimates, stdout = self.estimate('P', thresh=200)
        self.assertEqual(estimates, {'Proteobacteria': 872})
        self.assertRegex(stdout, r'Reads not distributed .*: 327\n')

if __name__ == '__main__':
    unittest.main()
