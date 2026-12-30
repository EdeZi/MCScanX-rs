"""Offline checks for the large 0.4.0 benchmark and its public replay."""
import csv
import hashlib
import io
import json
import tempfile
import unittest
import xml.etree.ElementTree as ET
from contextlib import redirect_stdout
from decimal import Decimal
from pathlib import Path
from unittest.mock import patch

import plot_large as plot
import plot_public
from large import compare


class ArchiveTests(unittest.TestCase):
    def test_figures_and_references(self):
        with redirect_stdout(io.StringIO()):
            values = plot.measurements()
        for draw in (plot.runtime, plot.compact, plot.memory, plot.memory_compact):
            path = plot.RESULTS / f"{plot.STEM}-{draw.__name__}.svg"
            self.assertEqual(draw(values), path.read_text(encoding="utf-8"))
        archive = json.loads(compare.ARCHIVE.read_text())
        d3 = json.loads((plot.RESULTS / "cluster-13465876.json").read_text())
        modern = d3["modes"]["modern"]
        self.assertEqual(archive["datasets"]["D3"]["output_sha256"],
                         modern["cpp"]["output_sha256"][".collinearity"])
        self.assertEqual(archive["programs"]["cpp"]["sha256"], modern["cpp_sha256"])
        prior = json.loads((plot.RESULTS / "cluster-13468396.json").read_text())
        self.assertEqual(archive["programs"]["rust"]["sha256"], prior["rust_sha256"])

    def test_plots_use_archived_ranges(self):
        with redirect_stdout(io.StringIO()):
            summaries = plot.measurements()
        with (plot.RESULTS / f"{plot.STEM}.tsv").open(encoding="utf-8") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        for key, summary in summaries.items():
            for prog in ("cpp", "rust"):
                sample = sorted(Decimal(row["seconds"]) for row in rows
                                if row["dataset"] == key and row["program"] == prog)
                self.assertEqual(len(sample), 4)
                self.assertEqual(summary[prog + "_range"], (sample[0], sample[-1]))
                self.assertEqual(summary[prog], (sample[1] + sample[2]) / 2)
        for draw in (plot.runtime, plot.compact):
            doc = ET.fromstring(draw(summaries))
            labels = [tag.text for tag in doc.findall(".//{*}text")]
            self.assertIn("Wall time (log scale)", labels)
            for summary in summaries.values():
                self.assertIn(f"{summary['ratio']:.0f}×", labels)

    def test_current_public_chart(self):
        source = plot.RESULTS / "public-0.4.0.tsv"
        with patch.object(plot_public, "STEM", source):
            self.assertEqual(plot_public.paper_chart(), source.with_suffix(".svg").read_text(
                encoding="utf-8"))

    def test_expected_scans(self):
        doc = (Path(__file__).parent / "large" / "structure.md").read_text(encoding="utf-8")
        rows = [line.split("|")[2:4] for line in doc.splitlines()
                if line.startswith("| ") and line.split("|")[2].strip()[0].isdigit()]
        self.assertEqual(len(rows), 5)
        for column in zip(*rows):
            seqs, matches, groups, eligible, visits = (int(s.replace(",", "")) for s in column)
            self.assertLessEqual(groups, seqs * (seqs + 1) // 2)
            self.assertLessEqual(eligible, groups)
            self.assertEqual(matches * eligible, visits)

    def test_sugarcane_panel(self):
        folder = Path(__file__).parent / "large"
        with (folder / "grass-sources.tsv").open(encoding="utf-8") as f:
            sources = list(csv.DictReader(f, delimiter="\t"))
        with (folder / "grass-counts.tsv").open(encoding="utf-8") as f:
            counts = list(csv.DictReader(f, delimiter="\t"))
        data = json.loads(compare.ARCHIVE.read_text())["datasets"]["D3"]
        prior = json.loads((plot.RESULTS / "cluster-13465876.json").read_text())
        self.assertEqual(data["input_sha256"],
                         {ext: v["sha256"] for ext, v in prior["input_before"].items()})
        self.assertEqual(len(sources), 11)
        self.assertEqual(len({s["prefix"] for s in sources}), 11)
        self.assertEqual(len(counts), len(sources))
        doc = (folder / "grass-panel.md").read_text(encoding="utf-8").splitlines()
        for src, row in zip(sources, counts):
            for field in ("prefix", "genome", "format"):
                self.assertEqual(src[field], row[field])
            for field in ("coordinates", "protein", "cds"):
                self.assertNotRegex(src[field], r"[/\\:]")
            kept = int(row["n_final_kept"])
            removed = sum(int(row[k]) for k in ("n_short_lt_min", "n_internal_stop",
                                                "n_isoforms_dropped"))
            self.assertEqual(int(row["n_matched_1to1"]), kept + removed)
            cells = [l for l in doc if l.startswith(f'| {src["prefix"]} |')]
            self.assertEqual(len(cells), 1)
            self.assertTrue(cells[0].endswith(f"| {kept:,} |"))
        self.assertEqual(sum(int(row["n_final_kept"]) for row in counts), data["genes"])

    def test_public_panel(self):
        data = json.loads(compare.ARCHIVE.read_text())["datasets"]["wheat"]
        folder = Path(__file__).parent / "large"
        sources = json.loads((folder / "wheat-sources.json").read_text())
        selected = json.loads((folder / "wheat-expected.json").read_text())
        self.assertEqual(len(selected), 11)
        self.assertEqual([x["url"].split("/")[-1] for x in sources],
                         [selected[t]["name"] for t in sorted(selected)])
        self.assertEqual(sum(v["counts"]["loci"] for v in selected.values()), data["genes"])
        hits = data["blast_rows_by_target_and_query"]
        self.assertEqual(set(hits), set(selected))
        for target, queries in hits.items():
            self.assertEqual(set(queries), set(selected) - {target})
            self.assertTrue(all(n > 0 for n in queries.values()))
        self.assertEqual(sum(sum(row.values()) for row in hits.values()), data["blast_rows"])


class ReplayTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.out = self.root / "output"
        self.prefix = self.root / "case"
        self.archive = json.loads(compare.ARCHIVE.read_text())
        self.programs = {k: self.root / k for k in ("cpp", "rust")}
        for name, f in self.programs.items():
            f.write_bytes(name.encode())
        self.ref = self.archive["datasets"]["wheat"]
        for ext in (".gff", ".blast"):
            f = self.prefix.with_suffix(ext)
            f.write_bytes(ext.encode())
            self.ref["input_sha256"][ext] = compare.sha(f)
        self.ref["output_sha256"] = hashlib.sha256(b"same\n").hexdigest()
        self.rust_result = b"same\n"

    def simulate(self):
        def fake(program, args, inputs, folder):
            folder.mkdir()
            path = folder / "case.collinearity"
            path.write_bytes(b"same\n" if program.name == "cpp" else self.rust_result)
            return path, 1.5, 2048

        with patch.object(compare, "run", fake), redirect_stdout(io.StringIO()):
            compare.benchmark(self.prefix, self.programs, self.out, self.archive)

    def test_balanced_pairs(self):
        self.simulate()
        with (self.out / "timings.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual([r["program"] for r in rows],
                         ["cpp", "rust", "rust", "cpp", "rust", "cpp", "cpp", "rust"])
        with self.assertRaises(FileExistsError):
            self.simulate()

    def test_refuse_changed_input(self):
        self.prefix.with_suffix(".blast").write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "positions or hits"):
            self.simulate()

    def test_refuse_mismatched_pair(self):
        self.rust_result = b"same\r\n"
        with self.assertRaisesRegex(ValueError, "Output mismatch"):
            self.simulate()

    def test_refuse_matching_but_wrong_outputs(self):
        self.ref["output_sha256"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "archived C\\+\\+"):
            self.simulate()
