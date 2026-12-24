import unittest

from run_public import ENGINES, check_group, metrics, schedule


class PublicValidationTest(unittest.TestCase):
    def test_orders_are_balanced_and_warmup_excluded(self):
        plan = list(schedule(True))
        measured = [order for output, i, order in plan if i > 0]
        self.assertEqual(len(set(measured)), 6)
        for engine in ENGINES:
            for pos in range(3):
                self.assertEqual(sum(row[pos] == engine for row in measured), 2)
        runs = [dict(engine=e, round=i, gnu_time_seconds=i or 99, max_rss_kib=100)
                for output, i, order in plan for e in order]
        self.assertEqual(metrics(runs)["cpp"]["median_s"], 3.5)
        with self.assertRaises(ValueError):
            metrics(runs[:10])

    def test_strict_output_sets(self):
        paths = {".collinearity": "A", ".html/at1.html": "B", ".tandem": "C"}
        html = {".html/at1.html"}
        group = {e: dict(paths) for e in ENGINES}
        self.assertTrue(check_group(group, True, html, "A"))
        self.assertFalse(check_group(group, True, html, "Z"))
        self.assertFalse(check_group(group, True, html | {".html/at2.html"}, "A"))
        group["rust_multi"].pop(".tandem")
        self.assertFalse(check_group(group, True, html, "A"))
        group["rust_multi"][".tandem"] = "D"
        self.assertFalse(check_group(group, True, html, "A"))
        self.assertFalse(check_group({e: {} for e in ENGINES}, False, set(), None))
