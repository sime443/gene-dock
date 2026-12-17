"""Check all eight offline views against their own paired aggregate scores."""
import re
import unittest

from genedock.robustness import CONTRASTS, STUDIES
from genedock.robustness.report import NAMES, PANELS, TITLES, html
from genedock.robustness.results import frozen


class RobustnessReport(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = frozen()
        cls.page = html(cls.data)

    def test_offline_scope_and_main_finding(self):
        self.assertNotRegex(self.page.lower(), r'<script|https?://|\bsrc=')
        self.assertIn("default-src 'none'", self.page)
        self.assertIn("Neither fallback beat the four-choice selector", self.page)
        self.assertIn("32 points below baseline", self.page)
        self.assertIn("no independent prostate test", self.page)
        self.assertIn("All 320 TCGA pancreatic pairs used baseline fallback", self.page)

    def test_switches_control_own_plot_and_matching_score_table(self):
        self.assertEqual(len(PANELS), 8)
        self.assertEqual(self.page.count('class="view"'), len(PANELS))
        for key in PANELS:
            first, second = CONTRASTS[key]
            with self.subTest(key=key):
                self.assertIn(f"#{first}:checked~#{second}:checked~#v-{key}", self.page)
                view = self.page.split(f'id="v-{key}"', 1)[1].split('</details>', 1)[0]
                self.assertIn(f"<h3>{NAMES[first]} − {NAMES[second]}</h3>", view)
                self.assertEqual(view.count('class="plot '), 8)  # scale and seven estimates
                self.assertEqual(view.count('Fallback only'), 1)
                rows = re.findall(r'<tr><th scope="row">([^<]+)</th>(.*?)</tr>', view)
                for (label, row), code in zip(rows, STUDIES, strict=True):
                    self.assertEqual(label, TITLES[code])
                    cols = re.findall(r'<td>(.*?)</td>', row)
                    r = self.data[code]
                    self.assertEqual(cols[0], f'{r["pairs"]:,}')
                    if r["status"] == "fallback_only":
                        self.assertEqual(cols[1:], ["—"]*7)
                        continue
                    models = r["models"]
                    self.assertEqual(cols[1:3], [f'{models[p]["auc"]:.5f}' for p in (first, second)])
                    diff = models[first]["points"] - models[second]["points"]
                    self.assertEqual(float(cols[5].replace("−", "-")), diff)
                    self.assertEqual(float(cols[3]) - float(cols[4]), diff)
                    if r["sites"] is None:
                        self.assertEqual(cols[-2:], ["—", "—"])
