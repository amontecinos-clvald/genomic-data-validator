import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import genomic_validator as g

class ValidatorTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.base = Path(self.tmp.name)
        self.root = self.base/'data'; self.root.mkdir()
        self.out = self.base/'result'
    def tearDown(self): self.tmp.cleanup()
    def put(self, name, text):
        p = self.root/name
        if name.endswith('.gz'):
            with gzip.open(p,'wt',encoding='ascii') as f: f.write(text)
        else: p.write_text(text)
        return p
    def run_scan(self, *extra):
        with patch.object(g.shutil, 'which', return_value=None):
            code = g.main(['--root', str(self.root), '--out', str(self.out), *map(str,extra)])
        return code
    def rows(self, filename):
        with (self.out/filename).open(newline='') as f: return list(csv.DictReader(f,delimiter='\t'))
    def sample_sheet(self, content):
        p=self.base/'samples.tsv'; p.write_text('sample_id\tread1\tread2\n'+content); return p
    def test_valid_fasta_fastq_vcf(self):
        self.put('reference.fa','>chr1\nACTGN\n>chr2\nAC\n')
        self.put('reads.fq.gz','@r1\nAC\nGT\n+\nII\nII\n')
        self.put('variants.vcf','##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t1\t.\tA\tC\t.\tPASS\t.\n')
        self.assertEqual(self.run_scan(),0)
        self.assertEqual([x['validation'] for x in self.rows('inventory.tsv')],['PASS']*3)
    def test_invalid_fasta_duplicate(self):
        self.put('a.fa','>a\nA\n>a\nT\n'); self.assertEqual(self.run_scan(),2)
    def test_empty_fasta_record(self):
        self.put('a.fa','>a\n>b\nT\n'); self.assertEqual(self.run_scan(),2)
    def test_protein_fasta(self):
        self.put('a.faa','>p\nMKWVTF*\n'); self.assertEqual(self.run_scan(),0)
    def test_fastq_short_quality(self):
        self.put('a.fq','@r\nAC\n+\nI\n'); self.assertEqual(self.run_scan(),2)
    def test_fastq_long_quality(self):
        self.put('a.fq','@r\nAC\n+\nIII\n'); self.assertEqual(self.run_scan(),2)
    def test_truncated_gzip(self):
        p=self.put('a.fq.gz','@r\nAC\n+\nII\n'); p.write_bytes(p.read_bytes()[:-5]); self.assertEqual(self.run_scan(),2)
    def test_bad_vcf_columns(self):
        self.put('a.vcf','##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t1\t.\tA\tC\t.\tPASS\n'); self.assertEqual(self.run_scan(),2)
    def test_empty_valid_vcf(self):
        self.put('a.vcf','##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'); self.assertEqual(self.run_scan(),0)
        self.assertEqual(self.rows('inventory.tsv')[0]['records'],'0')
    def test_pairs(self):
        self.put('R1.fq','@x/1\nAC\n+\nII\n'); self.put('R2.fq','@x/2\nGT\n+\nII\n')
        self.assertEqual(self.run_scan('--samples',self.sample_sheet('S1\tR1.fq\tR2.fq\n')),0)
        self.assertEqual(self.rows('sample_validation.tsv')[0]['reads_or_pairs'],'1')
    def test_pair_mismatch(self):
        self.put('R1.fq','@x/1\nAC\n+\nII\n'); self.put('R2.fq','@y/2\nGT\n+\nII\n')
        self.assertEqual(self.run_scan('--samples',self.sample_sheet('S1\tR1.fq\tR2.fq\n')),2)
    def test_unequal_pair_counts(self):
        self.put('R1.fq','@x/1\nAC\n+\nII\n@y/1\nAC\n+\nII\n'); self.put('R2.fq','@x/2\nGT\n+\nII\n')
        self.assertEqual(self.run_scan('--samples',self.sample_sheet('S1\tR1.fq\tR2.fq\n')),2)
    def test_metadata_traversal(self):
        self.put('a.fq','@x\nA\n+\nI\n')
        self.assertEqual(self.run_scan('--samples',self.sample_sheet('S1\t../a.fq\t\n')),2)
    def test_duplicate_sample(self):
        self.put('a.fq','@x\nA\n+\nI\n'); self.put('b.fq','@y\nA\n+\nI\n')
        self.assertEqual(self.run_scan('--samples',self.sample_sheet('S1\ta.fq\t\nS1\tb.fq\t\n')),2)
    def test_checksum_match(self):
        p=self.put('a.fa','>a\nAC\n'); m=self.base/'expected.tsv'; m.write_text('path\tsha256\na.fa\t'+hashlib.sha256(p.read_bytes()).hexdigest()+'\n')
        self.assertEqual(self.run_scan('--expected',m),0)
        self.assertEqual(self.rows('checksum_comparison.tsv')[0]['status'],'MATCH')
    def test_checksum_mismatch_and_missing(self):
        self.put('a.fa','>a\nAC\n'); m=self.base/'expected.tsv'; m.write_text('path\tsha256\na.fa\t'+'0'*64+'\nmissing.fa\t'+'1'*64+'\n')
        self.assertEqual(self.run_scan('--expected',m),2)
        self.assertEqual({r['status'] for r in self.rows('checksum_comparison.tsv')},{'MISMATCH','MISSING_OR_UNREADABLE'})
    def test_unknown_binary_not_pass(self):
        self.put('a.bam','fake'); self.assertEqual(self.run_scan(),1)
        self.assertEqual(self.rows('inventory.tsv')[0]['validation'],'NOT_VALIDATED')
    def test_index_not_pass(self):
        self.put('a.fa','>a\nAC\n'); self.put('a.fa.fai','fake'); self.assertEqual(self.run_scan(),1)
    def test_symlink_skipped(self):
        p=self.put('a.fa','>a\nAC\n'); (self.root/'alias.fa').symlink_to(p); self.assertEqual(self.run_scan(),1)
        self.assertEqual(self.rows('inventory.tsv')[1]['sha256'],'')
    def test_output_within_input_rejected(self):
        self.assertEqual(g.main(['--root',str(self.root),'--out',str(self.root/'out')]),2)
        self.assertFalse((self.root/'out').exists())
    def test_empty_dataset(self): self.assertEqual(self.run_scan(),2)
    def test_output_existing_rejected(self):
        self.out.mkdir(); self.assertEqual(self.run_scan(),2)
    def test_cli_launcher(self):
        self.put('a.fa','>a\nAC\n')
        exe=Path(g.__file__).parent/'scripts/genomic-data-validator'
        r=subprocess.run([str(exe),'--root',str(self.root),'--out',str(self.out)],capture_output=True,text=True)
        self.assertEqual(r.returncode,0,r.stderr)
        self.assertEqual(json.loads((self.out/'summary.json').read_text())['status'],'PASS')

if __name__ == '__main__': unittest.main()
