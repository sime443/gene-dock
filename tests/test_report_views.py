"""Regression checks for switching the four public V3.4 report comparisons."""

import re
import unittest

from genedock.adaptive import CODES, COMPARISONS
from genedock.adaptive.report import TABS
from genedock.adaptive.results import reference, render
from genedock.series.report import LABEL


class ReportViews(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        data, diagonal = reference()
        cls.studies = data["studies"]
        cls.html = render(data, diagonal)["index.html"]
        cls.views = re.findall(r'<div class="view v\d+".*?</p></div>', cls.html, re.S)

    def test_each_switch_owns_a_plot_summary_and_table(self):
        self.assertEqual(len(self.views), 4)
        self.assertEqual(self.html.count('class="callout"'), 4)
        for i, (_, title) in enumerate(TABS):
            panel = self.views[i]
            self.assertIn(f'id="c{i}" aria-controls="panel{i}"', self.html)
            self.assertIn(f'<label for="c{i}">{title}</label>', self.html)
            self.assertIn(f'#c{i}:checked~.v{i}', self.html)
            self.assertIn(f'id="panel{i}"', panel)
            self.assertIn(f'<h3 id="heading{i}">{title}</h3>', panel)
            self.assertIn(f'<h4>{title} · AUROC and ranking points</h4>', panel)
            self.assertEqual(panel.count('class="callout"'), 1)
            self.assertEqual(panel.count('class="plot"'), 6)
            self.assertEqual(panel.count('<table '), 1)
            self.assertIn(f'<table aria-label="{title} scores and points">', panel)

    def test_matching_pairs_and_scores_in_every_view(self):
        for (key, _), panel in zip(TABS, self.views, strict=True):
            first, second = COMPARISONS[key]
            rows = re.findall(r'<tr><th scope="row">([^<]+)</th>(.*?)</tr>', panel)
            for (label, row), code in zip(rows, CODES, strict=True):
                with self.subTest(key=key, code=code):
                    self.assertEqual(label, LABEL[code])
                    cells = re.findall(r'<td>(.*?)</td>', row)
                    study = self.studies[code]
                    self.assertEqual(cells[1], f'{study["support"]["pairs"]:,}')
                    if code == "PAAD" and first == "adaptive":
                        self.assertIn("Fallback only", panel)
                        self.assertEqual(cells[2], "—")
                        self.assertEqual(cells[-3:], ["—"] * 3)
                        continue
                    models = study["models"]
                    self.assertEqual(cells[2:4], [f'{models[k]["auc"]:.4f}' for k in (first, second)])
                    self.assertEqual(float(cells[-1].replace("−", "-")),
                                     models[first]["points"] - models[second]["points"])

    def test_ovarian_loss_and_recovery_have_separate_explanations(self):
        primary, baseline, sharpened, blend = self.views
        self.assertIn("−73 in ovary", primary)
        self.assertIn("Relative to baseline", baseline)
        self.assertIn("Sharpening recovered 105 net points in ovary", sharpened)
        self.assertIn("The fixed blend gained 3 net points in prostate", blend)
        for panel in (baseline, sharpened, blend):
            self.assertNotIn("−73 in ovary", panel)
        for panel in (sharpened, blend):
            self.assertNotIn("Fallback only", panel)

    def test_provenance_and_scope_are_explicit(self):
        for phrase in ("Gene Dock V3.4", "Frozen V3.3", "Gleason pattern sums 8–10 vs 4–7",
                       "FIGO stage IV vs I–III", "pathological N1–3 vs N0",
                       "combination on just 85 pairs", "0.7326", "0.7372",
                       "These two studies do not test the prostate result.",
                       "beating the graph by 36 points"):
            self.assertIn(phrase, self.html)
        self.assertNotIn("<script", self.html.lower())
        self.assertIn("default-src 'none'", self.html)
