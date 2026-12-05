"""Regression tests for the differential comparison, not for Rust internals."""

import json
from pathlib import Path
import tempfile
import unittest

from compare_outputs import compare_prefixes, main


def document(blocks, all_genes=20):
    genes = {gene for block in blocks for anchor in block["anchors"] for gene in anchor[:2]}
    header = """############### Parameters ###############
# MATCH_SCORE: 50
# MATCH_SIZE: 5
# GAP_PENALTY: -1
# OVERLAP_WINDOW: 5
# E_VALUE: 1e-05
# MAX GAPS: 25
############### Statistics ###############
# Number of collinear genes: {count}, Percentage: {pct:.2f}
# Number of all genes: {all_genes}
##########################################
""".format(count=len(genes), pct=100 * len(genes) / all_genes, all_genes=all_genes)
    rows = [header]
    for index, block in enumerate(blocks):
        number = block.get("number", index)
        rows.append("## Alignment {}: score={} e_value={} N={} {} {}\n".format(number, block.get("score", 250), block.get("evalue", "1e-20"), len(block["anchors"]), block.get("pair", "aa1&bb1"), block.get("strand", "plus")))
        for anchor_index, (g1, g2, ev) in enumerate(block["anchors"]):
            rows.append("{}-{}:\t{}\t{}\t{}\n".format(number, anchor_index, g1, g2, ev))
    return "".join(rows)


def block(first="a", second="b", **kwargs):
    return dict(anchors=[("{}{}".format(first, i), "{}{}".format(second, i), "1e-50") for i in range(5)], **kwargs)


class ComparatorTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.reference = Path(self.tmp.name) / "reference"
        self.candidate = Path(self.tmp.name) / "candidate"

    def write(self, ref, cand):
        Path(str(self.reference) + ".collinearity").write_text(ref, encoding="utf-8")
        Path(str(self.candidate) + ".collinearity").write_text(cand, encoding="utf-8")

    def compare(self, full=False):
        return compare_prefixes(self.reference, self.candidate, full)

    def test_exact_and_reordered_blocks(self):
        a, b = block(), block("c", "d", strand="minus")
        self.write(document([a, b]), document([a, b]))
        self.assertTrue(self.compare()["byte_identical"])
        self.write(document([a, b]), document([dict(b, number=42), dict(a, number=9)]))
        result = self.compare()
        self.assertTrue(result["equivalent"])
        self.assertFalse(result["byte_identical"])

    def test_equal_counts_changed_anchors_detected(self):
        changed = block()
        changed["anchors"][-1] = ("a4", "b3", "1e-50")
        # Keep the same set of genes by swapping two targets.
        changed["anchors"][-2] = ("a3", "b4", "1e-50")
        self.write(document([block()]), document([changed]))
        result = self.compare()
        self.assertFalse(result["equivalent"])
        self.assertFalse(result["errors"])
        self.assertIn("anchor_multiset", [d["kind"] for d in result["differences"]])

    def test_duplicate_blocks_are_not_collapsed(self):
        self.write(document([block(), block()]), document([block()]))
        result = self.compare()
        self.assertFalse(result["equivalent"])
        difference = next(d for d in result["differences"] if d["kind"] == "block_membership")
        self.assertEqual(difference["missing_blocks"], 1)

    def test_anchor_order_is_significant(self):
        changed = block()
        changed["anchors"] = list(reversed(changed["anchors"]))
        self.write(document([block()]), document([changed]))
        self.assertFalse(self.compare()["equivalent"])

    def test_numeric_fields_are_checked_even_at_small_evalues(self):
        for field, value in (("score", 251), ("evalue", "2e-20")):
            with self.subTest(field=field):
                self.write(document([block()]), document([block(**{field: value})]))
                self.assertFalse(self.compare()["equivalent"])
        changed = block()
        changed["anchors"][0] = ("a0", "b0", "2e-50")
        self.write(document([block()]), document([changed]))
        self.assertFalse(self.compare()["equivalent"])

    def test_numeric_spelling_can_differ(self):
        self.write(document([block()]), document([block(score="250.0", evalue="0.00000000000000000001")]))
        self.assertTrue(self.compare()["equivalent"])

    def test_parameters_and_summary_are_significant(self):
        original = document([block()])
        for changed in (original.replace("MAX GAPS: 25", "MAX GAPS: 26"), document([block()], all_genes=21)):
            self.write(original, changed)
            self.assertFalse(self.compare()["equivalent"])

    def test_missing_truncated_and_malformed_outputs_are_errors(self):
        valid = document([block()])
        self.write(valid, valid)
        Path(str(self.candidate) + ".collinearity").unlink()
        self.assertEqual(self.compare()["status"], "error")
        for invalid in ("", "\n".join(valid.splitlines()[:-1]), valid.replace("N=5", "N=6"), valid.replace("e_value=1e-20", "e_value=nan"), valid.replace("0-2:", "0-3:"), valid + "garbage\n", valid.replace("collinear genes: 10", "collinear genes: 9")):
            with self.subTest(invalid=invalid[-60:]):
                self.write(valid, invalid)
                self.assertEqual(self.compare()["status"], "error")

    def full_files(self, ref_html="<table><tr><td>a0</td></tr></table>", cand_html=None):
        for prefix, html in ((self.reference, ref_html), (self.candidate, ref_html if cand_html is None else cand_html)):
            directory = Path(str(prefix) + ".html")
            directory.mkdir(exist_ok=True)
            (directory / "aa1.html").write_text(html, encoding="utf-8")

    def test_full_html_whitespace_and_content(self):
        self.write(document([block()]), document([block()]))
        self.full_files(cand_html="<table>\n<tr>\n<td>a0</td></tr></table>")
        result = self.compare(full=True)
        self.assertTrue(result["equivalent"])
        self.assertFalse(result["byte_identical"])
        self.full_files(cand_html="<table><tr><td>changed</td></tr></table>")
        self.assertFalse(self.compare(full=True)["equivalent"])

    def test_full_missing_html_is_error(self):
        self.write(document([block()]), document([block()]))
        self.assertEqual(self.compare(full=True)["status"], "error")

    def test_tandem_duplicates_and_missing_file(self):
        self.write(document([block()]), document([block()]))
        self.full_files()
        Path(str(self.reference) + ".tandem").write_text("a0,a1\na0,a1\n", encoding="utf-8")
        Path(str(self.candidate) + ".tandem").write_text("a0,a1\n", encoding="utf-8")
        self.assertFalse(self.compare(full=True)["equivalent"])
        Path(str(self.candidate) + ".tandem").unlink()
        self.assertFalse(self.compare(full=True)["equivalent"])

    def test_cli_exit_codes_and_json_report(self):
        report_path = Path(self.tmp.name) / "report.json"
        args = ["--reference", str(self.reference), "--candidate", str(self.candidate), "--report", str(report_path)]
        self.write(document([block()]), document([block()]))
        self.assertEqual(main(args), 0)
        self.assertTrue(json.loads(report_path.read_text())["equivalent"])
        self.write(document([block()]), document([block(score=251)]))
        self.assertEqual(main(args), 1)
        self.write(document([block()]), "truncated")
        self.assertEqual(main(args), 2)


if __name__ == "__main__":
    unittest.main()
