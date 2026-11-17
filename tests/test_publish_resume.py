#!/usr/bin/env python3
"""Publication regression: python3 -m unittest discover -s tests -v.

The integration test requires Nextflow on PATH (or NEXTFLOW=/path/to/nextflow).
It uses the repository's actual publication directives with tiny text outputs,
and needs no VCF tools, R packages, containers, cluster or biological data.
All workflow files, caches, traces and published results live in /tmp.
"""

import csv
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import unittest


MAIN = Path(__file__).resolve().parents[1] / "main.nf"
NEXTFLOW = os.environ.get("NEXTFLOW") or shutil.which("nextflow")


def process_body(name):
    text = MAIN.read_text()
    match = re.search(r"^process " + re.escape(name) + r" \{\n(.*?)(?=^process |^workflow |\Z)",
                      text, re.MULTILINE | re.DOTALL)
    if not match:
        raise AssertionError(f"Process {name} not found in {MAIN}")
    return match.group(1)


def publications(name):
    lines = re.findall(r"^\s*publishDir[^\n]+", process_body(name), re.MULTILINE)
    if not lines:
        raise AssertionError(f"Process {name} has no publication directives")
    return "\n".join(line.strip() for line in lines)


class PublicationDirectivesTests(unittest.TestCase):
    def test_all_publications_explicitly_overwrite(self):
        directives = re.findall(r"^\s*publishDir[^\n]+", MAIN.read_text(), re.MULTILINE)
        self.assertTrue(directives)
        for directive in directives:
            with self.subTest(directive=directive.strip()):
                self.assertRegex(directive, r"\boverwrite\s*:\s*true\b")
                self.assertIn("mode: 'copy'", directive)

    def test_normalized_bcf_and_index_remain_published(self):
        filtering = process_body("FILTER_VARIANTS")
        self.assertIn("pattern: 'calls.norm.bcf*'", publications("FILTER_VARIANTS"))
        self.assertRegex(filtering,
                         r"tuple path\('calls\.norm\.bcf'\), path\('calls\.norm\.bcf\.csi'\)")


@unittest.skipUnless(NEXTFLOW, "Nextflow is required for the resume integration test")
class PublishResumeIntegrationTests(unittest.TestCase):
    def test_recalculation_and_cached_republication(self):
        with tempfile.TemporaryDirectory(prefix="vista-publish-resume-", dir="/tmp") as temp:
            root = Path(temp)
            pipeline = root / "main.nf"
            # Reuse production directives verbatim: this test fails if their
            # overwrite options are removed, rather than testing a separate fix.
            fixture = r'''nextflow.enable.dsl = 2
params.outdir = 'published'
params.revision = 'first'

process SEED {
    output:
    path 'seed.txt'
    script:
    """
    printf 'seed\\n' > seed.txt
    """
}

process RECALCULATE {
    @FILTER_PUBLICATIONS@
    input:
    path seed
    val revision
    output:
    path('calls.*'), emit: variants
    path('variant.stats.txt'), emit: stats
    script:
    """
    cat '${seed}' > calculation.txt
    printf 'revision=${revision}\\n' >> calculation.txt
    cp calculation.txt calls.filtered.vcf.gz
    cp calculation.txt calls.filtered.vcf.gz.csi
    cp calculation.txt calls.norm.bcf
    cp calculation.txt calls.norm.bcf.csi
    cp calculation.txt variant.stats.txt
    """
}

process ANALYSE {
    @PCA_PUBLICATIONS@
    input:
    path variants
    output:
    path 'PCA_result.txt'
    script:
    """
    cat calls.filtered.vcf.gz > PCA_result.txt
    """
}

process REPORT {
    @REPORT_PUBLICATIONS@
    input:
    path stats
    output:
    path 'QC_summary.*'
    script:
    """
    cat '${stats}' > QC_summary.pdf
    cp QC_summary.pdf QC_summary.html
    """
}

workflow {
    SEED()
    RECALCULATE(SEED.out, params.revision)
    ANALYSE(RECALCULATE.out.variants)
    REPORT(RECALCULATE.out.stats)
}
'''
            fixture = fixture.replace("@FILTER_PUBLICATIONS@", publications("FILTER_VARIANTS"))
            fixture = fixture.replace("@PCA_PUBLICATIONS@", publications("PCA"))
            fixture = fixture.replace("@REPORT_PUBLICATIONS@", publications("R_QC_REPORT"))
            pipeline.write_text(fixture)
            config = root / "nextflow.config"
            # -C isolates this fixture from pipeline/cluster/user configuration.
            config.write_text("process.executor = 'local'\nprocess.cpus = 1\n"
                              "process.memory = '128 MB'\n"
                              "trace.fields = 'task_id,hash,name,status,exit,workdir'\n")
            outdir = root / "published"
            outdir.mkdir()
            unrelated = outdir / "other_analysis.txt"
            unrelated.write_text("retain unrelated result\n")
            outputs = [
                "variants/calls.filtered.vcf.gz", "variants/calls.filtered.vcf.gz.csi",
                "variants/calls.norm.bcf", "variants/calls.norm.bcf.csi",
                "QC/variants/variant.stats.txt", "population_genomics/pca/PCA_result.txt",
                "QC/summary/QC_summary.pdf", "QC/summary/QC_summary.html",
            ]

            def run(number, revision, resume=False):
                trace = root / f"trace{number}.tsv"
                command = [NEXTFLOW, "-C", str(config), "run", str(pipeline),
                           "-ansi-log", "false", "-work-dir", str(root / "work"),
                           "-with-trace", str(trace), "--outdir", str(outdir),
                           "--revision", revision]
                if resume:
                    command.append("-resume")
                env = os.environ.copy()
                env["NXF_DISABLE_CHECK_LATEST"] = "true"
                result = subprocess.run(command, cwd=root, env=env, capture_output=True,
                                        text=True, timeout=180)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                with trace.open() as handle:
                    tasks = {row["name"]: row for row in csv.DictReader(handle, delimiter="\t")}
                self.assertEqual(set(tasks), {"SEED", "RECALCULATE", "ANALYSE", "REPORT"})
                return tasks

            def assert_content(revision):
                expected = f"seed\nrevision={revision}\n"
                for name in outputs:
                    with self.subTest(output=name, revision=revision):
                        self.assertEqual((outdir / name).read_text(), expected)
                self.assertEqual(unrelated.read_text(), "retain unrelated result\n")

            first = run(1, "first")
            self.assertTrue(all(task["status"] == "COMPLETED" for task in first.values()))
            assert_content("first")

            second = run(2, "second", resume=True)
            self.assertEqual(second["SEED"]["status"], "CACHED")
            self.assertEqual(second["SEED"]["hash"], first["SEED"]["hash"])
            self.assertEqual(second["SEED"]["workdir"], first["SEED"]["workdir"])
            for name in ("RECALCULATE", "ANALYSE", "REPORT"):
                self.assertEqual(second[name]["status"], "COMPLETED")
                self.assertNotEqual(second[name]["hash"], first[name]["hash"])
            assert_content("second")

            # Cached publication must also replace stale destinations, without
            # executing the analyses again. This catches the resume default.
            for name in outputs:
                (outdir / name).write_text("stale published content\n")
            third = run(3, "second", resume=True)
            for name, task in third.items():
                self.assertEqual(task["status"], "CACHED")
                self.assertEqual(task["hash"], second[name]["hash"])
                self.assertEqual(task["workdir"], second[name]["workdir"])
            assert_content("second")


if __name__ == "__main__":
    unittest.main()
