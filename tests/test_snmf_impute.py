#!/usr/bin/env python3
"""Real LEA regression tests: python3 -m unittest discover -s tests -v.

Requires Rscript and LEA. Inputs and analysis outputs are isolated in /tmp.
"""

from pathlib import Path
import random
import shutil
import subprocess
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "snmf_impute.R"
SAMPLES = ["zebra", "alpha", "sample_10", "sample_2", "beta", "i6",
           "i7", "i8", "i9", "i10", "i11", "i12"]


@unittest.skipUnless(shutil.which("Rscript"), "Rscript is required")
class SnmfImputeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        available = subprocess.run([
            "Rscript", "-e",
            'quit(status=if(requireNamespace("LEA",quietly=TRUE)) 0 else 1)',
        ], capture_output=True, text=True, timeout=60)
        if available.returncode:
            raise unittest.SkipTest("R package LEA is required")

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="vista-snmf-impute-", dir="/tmp")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.geno = self.root / "input.geno"
        self.order = self.root / "sample_order.tsv"
        self.alpha = self.root / "alpha_selected.txt"
        self.order.write_text("\n".join(SAMPLES) + "\n")
        self.alpha.write_text("10\n")
        rng = random.Random(42)
        self.rows = [[rng.randrange(3) for _ in SAMPLES] for _ in range(200)]

    def write_geno(self):
        self.geno.write_text("\n".join("".join(map(str, row)) for row in self.rows) + "\n")

    def run_imputation(self, k=2):
        original = self.geno.read_bytes()
        result = subprocess.run([
            "Rscript", str(SCRIPT), str(self.geno), str(self.order), str(self.alpha),
            str(k), "1", "1", "42", "mode",
        ], cwd=self.root, capture_output=True, text=True, timeout=120)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(self.geno.read_bytes(), original, "input genotypes were modified")
        self.assertEqual((self.root / "imputed_sample_order.txt").read_bytes(),
                         self.order.read_bytes())
        for name in ("imputed_input.lfmm", "imputed_input.lfmm_imputed.lfmm",
                     "imputed_genotypes.lfmm", "imputed_sample_order.txt",
                     "imputed_parameters.txt"):
            self.assertTrue((self.root / name).is_file(), f"missing existing output {name}")
        return result

    def read_output(self):
        matrix = [[int(value) for value in line.split()]
                  for line in (self.root / "imputed_genotypes.lfmm").read_text().splitlines()]
        self.assertEqual(len(matrix), len(self.order.read_text().splitlines()))
        self.assertTrue(all(len(row) == len(self.rows) for row in matrix))
        self.assertLessEqual({value for row in matrix for value in row}, {0, 1, 2})
        return matrix

    def test_complete_genotypes_skip_snmf_and_preserve_lfmm_output(self):
        self.write_geno()
        reference = self.root / "expected.lfmm"
        conversion = subprocess.run([
            "Rscript", "-e",
            'a<-commandArgs(TRUE);LEA::geno2lfmm(a[1],a[2],force=TRUE)',
            str(self.geno), str(reference),
        ], cwd=self.root, capture_output=True, text=True, timeout=60)
        self.assertEqual(conversion.returncode, 0, conversion.stdout + conversion.stderr)

        self.run_imputation()
        for name in ("imputed_input.lfmm", "imputed_input.lfmm_imputed.lfmm",
                     "imputed_genotypes.lfmm"):
            self.assertEqual((self.root / name).read_bytes(), reference.read_bytes())
        matrix = self.read_output()
        self.assertEqual(matrix, [list(column) for column in zip(*self.rows)])
        self.assertFalse(list(self.root.glob("input.snmf*")),
                         "complete data unexpectedly created an sNMF project")
        parameters = (self.root / "imputed_parameters.txt").read_text()
        self.assertIn("K=2; run=NA; alpha=10; method=mode", parameters)
        self.assertIn("imputation=skipped", parameters)

    def test_complete_small_matrix_ignores_unused_imputation_k(self):
        self.order.write_text("zebra\nalpha\n")
        self.rows = [[0, 2], [1, 0], [2, 1]]
        self.write_geno()
        # K exceeds the sample count, but there is no sNMF fit to configure.
        self.run_imputation(k=5)
        self.assertEqual(self.read_output(), [[0, 1, 2], [2, 0, 1]])
        self.assertFalse(list(self.root.glob("input.snmf*")))
        parameters = (self.root / "imputed_parameters.txt").read_text()
        self.assertIn("K=5; run=NA; alpha=10; method=mode", parameters)
        self.assertIn("imputation=skipped", parameters)

    def test_missing_genotype_after_first_read_chunk_reaches_imputation_validation(self):
        self.order.write_text("zebra\nalpha\n")
        self.geno.write_text("01\n" * 350000 + "09\n")
        self.assertGreater(self.geno.stat().st_size, 1024 * 1024)
        # Invalid fitting K avoids a large fit while showing that the sole late
        # missing call entered the existing imputation path, rather than skipping.
        result = subprocess.run([
            "Rscript", str(SCRIPT), str(self.geno), str(self.order), str(self.alpha),
            "5", "1", "1", "42", "mode",
        ], cwd=self.root, capture_output=True, text=True, timeout=60)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Require 2 <= --impute_k < number of samples", result.stderr)
        self.assertFalse((self.root / "imputed_genotypes.lfmm").exists())
        self.assertFalse(list(self.root.glob("input.snmf*")))

    def test_missing_genotype_in_last_snp_uses_existing_imputation(self):
        # A late missing call must be found even when all earlier rows are complete.
        self.rows[-1][-1] = 9
        self.write_geno()
        self.run_imputation()
        matrix = self.read_output()
        for snp, row in enumerate(self.rows):
            for sample, genotype in enumerate(row):
                if genotype != 9:
                    self.assertEqual(matrix[sample][snp], genotype,
                                     f"called genotype changed at SNP {snp}, sample {sample}")
        self.assertTrue(list(self.root.glob("input.snmf*")),
                        "missing data did not create an sNMF project")
        self.assertTrue((self.root / "imputed_input.lfmm_imputed.lfmm").is_file())
        self.assertEqual((self.root / "imputed_parameters.txt").read_text(),
                         "K=2; run=1; alpha=10; method=mode\n")


if __name__ == "__main__":
    unittest.main()
