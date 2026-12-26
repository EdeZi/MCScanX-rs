import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from check_regression import check_d3, check_tsv, HERE


class ArchiveChecks(unittest.TestCase):
    def test_pinned_inputs_and_all_four_outputs(self):
        ref = json.loads((HERE / "results/cluster-13465876.json").read_text())
        args = SimpleNamespace(threads=4, output=Path("unused"), rust=Path("test"), d3_prefix=Path("d3"))
        results = [{"status": "ok", "output_sha256": ref["modes"][mode]["cpp"]["output_sha256"]}
                   for mode in ("modern", "legacy") for _ in range(2)]
        with patch("check_regression.input_info", return_value=ref["input_before"]), \
                patch("check_regression.execute", side_effect=results) as run:
            report = {"runs": {}}
            check_d3(args, report)
            self.assertEqual(len(report["runs"]), 4)
            self.assertEqual(run.call_args_list[0].args[3], ["-a", "-t", "1"])
            self.assertEqual(run.call_args_list[-1].args[3], ["-a", "-t", "4", "--legacy-evalue"])
        with patch("check_regression.input_info", return_value={}), patch("check_regression.execute") as run:
            with self.assertRaisesRegex(ValueError, "input hashes"):
                check_d3(args, {"runs": {}})
            run.assert_not_called()
        with patch("check_regression.input_info", return_value=ref["input_before"]), \
                patch("check_regression.execute", return_value={"status": "ok", "output_sha256": {}}):
            with self.assertRaisesRegex(ValueError, "differs"):
                check_d3(args, {"runs": {}})

    def test_wrong_anchor_in_tsv_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            stem = Path(tmp) / "demo"
            stem.with_suffix(".collinearity").write_text(
                "## Alignment 2: score=50.0 e_value=1e-10 N=1 aa1&bb2 minus\n  2-  0:\tx\ty\t1e-40\n")
            header = "block_id chr1 gene1 pos1 chr2 gene2 pos2 strand block_score block_evalue hit_evalue\n"
            row = "2 aa1 x 1 bb2 y 3 - 50.0 1e-10 1e-40\n"
            stem.with_suffix(".tsv").write_text(header + row)
            check_tsv(stem, {"x": ("aa1", "1"), "y": ("bb2", "3")})
            for bad in ["", row.replace(" y ", " z "), row.replace(" x 1 ", " x 2 "), row + row]:
                stem.with_suffix(".tsv").write_text(header + bad)
                with self.assertRaises(ValueError):
                    check_tsv(stem, {"x": ("aa1", "1"), "y": ("bb2", "3")})
