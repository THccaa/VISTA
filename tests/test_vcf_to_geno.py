#!/usr/bin/env python3
"""Run with `python3 -m unittest discover -s tests -v` (bcftools on PATH).

The LEA integration test also runs when Rscript and the LEA package are available.
All VCF fixtures and analysis outputs are created in a temporary directory.
"""

import gzip
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


CONVERTER = Path(__file__).resolve().parents[1] / "scripts" / "vcf_to_geno.sh"
SAMPLES = ["zebra", "alpha", "sample_10", "sample_2", "beta", "i6", "i7",
           "i8", "i9", "i10", "i11", "i12", "i13", "i14"]
GENOTYPES = ["0/0", "0|0", "0/1", "1/0", "0|1", "1|0", "1/1", "1|1",
             "./.", ".|.", ".", "0/.", ".|1", "./0"]
ENCODED = "22111100999999"


@unittest.skipUnless(shutil.which("bcftools"), "bcftools is required")
class VcfToGenoTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="vista-vcf-to-geno-")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)

    def write_vcf(self, name="input.vcf.gz", rows=None, samples=SAMPLES, gt_header=True):
        if rows is None:
            rows = [(1, "A", "G", GENOTYPES),
                    (2, "C", "T", list(reversed(GENOTYPES))),
                    (3, "G", "A", ["0/1"] * len(samples))]
        header = ["##fileformat=VCFv4.2", "##contig=<ID=chr1,length=1000000>"]
        if gt_header:
            header.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
        else:
            header.append('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">')
        columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
        if samples:
            columns += "\tFORMAT\t" + "\t".join(samples)
        lines = header + [columns]
        for pos, ref, alt, genotypes in rows:
            line = f"chr1\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t."
            if samples:
                line += "\t" + ("GT" if gt_header else "DP") + "\t" + "\t".join(genotypes)
            lines.append(line)
        path = self.root / name
        with gzip.open(path, "wt") as handle:
            handle.write("\n".join(lines) + "\n")
        return path

    def convert(self, vcf, prefix="output", env=None):
        geno = self.root / f"{prefix}.geno"
        order = self.root / f"{prefix}.samples.tsv"
        result = subprocess.run(["bash", str(CONVERTER), str(vcf), str(geno), str(order)],
                                capture_output=True, text=True, env=env)
        return result, geno, order

    def assert_valid(self, result, geno, order, expected):
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(geno.read_text(), "\n".join(expected) + "\n")
        rows = geno.read_text().splitlines()
        self.assertEqual(len(rows), len(expected))
        self.assertTrue(all(len(row) == len(SAMPLES) for row in rows))
        self.assertLessEqual(set("".join(rows)), set("0129"))
        self.assertEqual(order.read_text(), "\n".join(SAMPLES) + "\n")

    def test_exact_encoding_shape_and_sample_order(self):
        vcf = self.write_vcf(name="input with spaces.vcf.gz")
        result, geno, order = self.convert(vcf)
        self.assert_valid(result, geno, order, [ENCODED, ENCODED[::-1], "1" * len(SAMPLES)])
        header_order = subprocess.check_output(["bcftools", "query", "-l", str(vcf)], text=True)
        self.assertEqual(order.read_text(), header_order)
        self.assertRegex(result.stderr + result.stdout, r"(?i)(3\s+SNPs|SNPs[^\n]*3)")
        self.assertRegex(result.stderr + result.stdout, r"(?i)(14\s+samples|samples[^\n]*14)")

    def test_full_and_pruned_vcf_paths(self):
        full = self.write_vcf(name="calls.filtered.vcf.gz")
        pruned = self.root / "calls.LDpruned.vcf.gz"
        subprocess.run(["bcftools", "view", "-i", "POS<=2", "-Oz", "-o", str(pruned), str(full)],
                       check=True, capture_output=True, text=True)
        self.assert_valid(*self.convert(full, "full"),
                          [ENCODED, ENCODED[::-1], "1" * len(SAMPLES)])
        self.assert_valid(*self.convert(pruned, "pruned"), [ENCODED, ENCODED[::-1]])

    def test_rejects_unsupported_sites_and_genotypes(self):
        cases = [
            ("multiallelic_unobserved", "A", "G,T", "0/1"),
            ("multiallelic_called", "A", "G,T", "1/2"),
            ("insertion", "A", "AG", "0/1"),
            ("deletion", "AG", "A", "0/1"),
            ("symbolic", "A", "<DEL>", "0/1"),
            ("spanning_deletion", "A", "*", "0/1"),
            ("no_alternate", "A", ".", "0/0"),
            ("haploid_ref", "A", "G", "0"),
            ("haploid_alt", "A", "G", "1"),
            ("triploid", "A", "G", "0/1/1"),
            ("triploid_missing", "A", "G", "././."),
            ("triploid_phased", "A", "G", "0|1|0"),
            ("invalid_index", "A", "G", "0/2"),
            ("invalid_index_missing", "A", "G", "2/."),
            ("invalid_separator", "A", "G", "0\\1"),
        ]
        for label, ref, alt, genotype in cases:
            with self.subTest(label=label):
                gts = [genotype] + ["0/1"] * (len(SAMPLES) - 1)
                # A valid row first also exercises failure after partial streaming output.
                vcf = self.write_vcf(name=f"{label}.vcf.gz",
                                     rows=[(1, "A", "G", GENOTYPES), (2, ref, alt, gts)])
                result, geno, order = self.convert(vcf, label)
                self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertFalse(geno.exists(), "failed conversion published partial GENO")
                self.assertFalse(order.exists(), "failed conversion published sample order")

    def test_failure_preserves_existing_outputs(self):
        bad = self.write_vcf(rows=[(1, "A", "G,T", GENOTYPES)])
        geno = self.root / "existing.geno"
        order = self.root / "existing.samples.tsv"
        geno.write_text("old genotypes\n")
        order.write_text("old samples\n")
        result, _, _ = self.convert(bad, "existing")
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(geno.read_text(), "old genotypes\n")
        self.assertEqual(order.read_text(), "old samples\n")

    def test_rejects_empty_inputs_and_missing_gt_definition(self):
        inputs = [
            self.write_vcf(name="no-records.vcf.gz", rows=[]),
            self.write_vcf(name="no-samples.vcf.gz", samples=[], rows=[(1, "A", "G", [])]),
            self.write_vcf(name="no-gt.vcf.gz", gt_header=False,
                           rows=[(1, "A", "G", ["10"] * len(SAMPLES))]),
            self.root / "does-not-exist.vcf.gz",
        ]
        for i, vcf in enumerate(inputs):
            with self.subTest(vcf=vcf.name):
                result, geno, order = self.convert(vcf, f"invalid{i}")
                self.assertNotEqual(result.returncode, 0)
                self.assertFalse(geno.exists())
                self.assertFalse(order.exists())

    def fake_query_env(self, data, status=0, diagnostic=""):
        # Use a narrow query stub for malformed query output and a late producer
        # failure, which a valid VCF cannot reliably express across htslib versions.
        bindir = self.root / "mock-bin"
        bindir.mkdir(exist_ok=True)
        executable = bindir / "bcftools"
        executable.write_text("#!/usr/bin/env python3\n"
                              "import sys\n"
                              "if '-l' in sys.argv:\n"
                              f"    sys.stdout.write({(''.join(s + chr(10) for s in SAMPLES))!r})\n"
                              "else:\n"
                              f"    sys.stdout.write({data!r})\n"
                              f"    sys.stderr.write({diagnostic!r})\n"
                              f"    sys.exit({status})\n")
        executable.chmod(0o755)
        env = os.environ.copy()
        env["PATH"] = str(bindir) + os.pathsep + env["PATH"]
        return env

    def test_rejects_query_sample_count_mismatch(self):
        vcf = self.write_vcf()
        for count in (len(SAMPLES) - 1, len(SAMPLES) + 1):
            with self.subTest(count=count):
                data = "chr1\t1\tA\tG" + "\t0/1" * count + "\n"
                result, geno, order = self.convert(vcf, f"count{count}", self.fake_query_env(data))
                self.assertNotEqual(result.returncode, 0)
                self.assertFalse(geno.exists())
                self.assertFalse(order.exists())

    def test_propagates_bcftools_failure_after_valid_output(self):
        vcf = self.write_vcf()
        data = "chr1\t1\tA\tG" + "\t0/1" * len(SAMPLES) + "\n"
        result, geno, order = self.convert(vcf, env=self.fake_query_env(data, status=19))
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(geno.exists())
        self.assertFalse(order.exists())

    def test_rejects_bcftools_parser_error_with_zero_exit_status(self):
        vcf = self.write_vcf()
        data = "chr1\t1\tA\tG" + "\t0/1" * len(SAMPLES) + "\n"
        diagnostic = "[E::vcf_parse_format_fill5] Invalid character in GT at chr1:2\n"
        result, geno, order = self.convert(
            vcf, env=self.fake_query_env(data, status=0, diagnostic=diagnostic))
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(diagnostic, result.stderr)
        self.assertNotIn("Converted ", result.stderr + result.stdout)
        self.assertFalse(geno.exists())
        self.assertFalse(order.exists())

    @unittest.skipUnless(shutil.which("Rscript"), "Rscript is required for LEA integration")
    def test_lea_snmf_accepts_geno(self):
        available = subprocess.run(["Rscript", "-e",
                                    'quit(status=if(requireNamespace("LEA",quietly=TRUE)) 0 else 1)'],
                                   capture_output=True, text=True)
        if available.returncode:
            self.skipTest("R package LEA is unavailable")
        rows = []
        for pos in range(1, 61):
            shift = pos % len(GENOTYPES)
            rows.append((pos, "A", "G", GENOTYPES[shift:] + GENOTYPES[:shift]))
        vcf = self.write_vcf(rows=rows)
        result, geno, _ = self.convert(vcf)
        self.assertEqual(result.returncode, 0, result.stderr)
        fit = subprocess.run([
            "Rscript", "-e",
            'a<-commandArgs(TRUE);p<-LEA::snmf(a[1],K=2,project="new",repetitions=1,'
            'CPU=1,entropy=TRUE,percentage=.1,iterations=50,seed=42);'
            'q<-LEA::Q(p,K=2,run=1);stopifnot(nrow(q)==14L,ncol(q)==2L,all(is.finite(q)))',
            str(geno),
        ], cwd=self.root, capture_output=True, text=True, timeout=120)
        self.assertEqual(fit.returncode, 0, fit.stdout + fit.stderr)


if __name__ == "__main__":
    unittest.main()
