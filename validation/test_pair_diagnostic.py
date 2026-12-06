"""Validate isolation before using reduced inputs to diagnose a discrepancy."""
from pathlib import Path
import tempfile
import unittest

from compare_outputs import read_collinearity
from run_pair_diagnostic import extract_cases
from run_validation import file_info
from test_compare_outputs import block, document


class PairIsolationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.gff = self.root / "original.gff"
        self.blast = self.root / "original.blast"
        self.col = self.root / "original.collinearity"
        self.gff.write_text("".join(f"{chrom}\t{gene}{i}\t{i*1000+100}\n"
                                    for chrom, gene in (("aa1", "a"), ("bb1", "b"), ("cc1", "c"), ("dd1", "d")) for i in range(5)))
        self.blast.write_text("a0\tb0\tretained-forward\nb0\ta0\tretained-reciprocal\nc0\td0\texcluded\na0\tc0\texcluded\n")
        self.col.write_text(document([block(pair="aa1&bb1"), block("c", "d", pair="cc1&dd1")]))
        self.report = {"input_before": {".gff": file_info(self.gff), ".blast": file_info(self.blast)},
                       "reference_before": file_info(self.col),
                       "reference_statistics": {"statistics": {"all_genes": 20}},
                       "runs": [{"mode": "legacy", "threads": 1, "repetition": 1,
                                 "prefix": str(self.root / "original"),
                                 "output_sha256": {".collinearity": file_info(self.col)["sha256"]}}]}

    def test_preserves_global_gff_and_reciprocal_hits_and_recounts_projection(self):
        cases = extract_cases(self.report, self.root, ["aa1&bb1"])
        prefix = cases[0]["prefix"]
        self.assertEqual(Path(prefix+".gff").read_bytes(), self.gff.read_bytes())
        self.assertEqual(Path(prefix+".blast").read_text(), "a0\tb0\tretained-forward\nb0\ta0\tretained-reciprocal\n")
        result = read_collinearity(self.root / "case-1" / "expected-module.collinearity")
        self.assertEqual(len(result["blocks"]), 1)
        self.assertEqual(result["statistics"], {"all_genes": 20, "collinear_genes": 10, "percentage": 50.0})

    def test_changed_original_input_is_rejected(self):
        self.blast.write_text(self.blast.read_text()+"a1\tb1\tnew\n")
        with self.assertRaisesRegex(ValueError, "Source changed"):
            extract_cases(self.report, self.root, ["aa1&bb1"])


if __name__ == "__main__":
    unittest.main()
