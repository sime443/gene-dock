"""Cross-check the four offline comparison controls and their underlying totals."""
import re
import unittest

from genedock.shift import BANDS, COMPARISONS, METRICS, STUDIES
from genedock.shift.report import ORDER, SECTIONS, html, label, signed
from genedock.shift.results import frozen


class SiteReport(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = frozen()
        cls.page = html(cls.data)

    def test_static_content_and_limits(self):
        self.assertNotRegex(self.page.lower(), r'<script|https?://|\bsrc=|\bonclick\s*=')
        self.assertIn("default-src 'none'", self.page)
        self.assertIn("177 of 578 cases", self.page)
        self.assertIn("at least half", self.page)
        self.assertIn("no matching mutation record", self.page)
        self.assertIn("2 × 10 / 974", self.page)
        self.assertIn("<b>0.02054</b>", self.page)
        self.assertIn("<b>0.06805</b>", self.page)
        self.assertIn("−80 points at one site, +7 elsewhere", self.page)
        ids = re.findall(r' id="([^"]+)"', self.page)
        self.assertEqual(len(ids), len(set(ids)))
        for target in re.findall(r'href="#([^"]+)"', self.page):
            self.assertIn(target, ids)

    def test_each_switch_controls_three_matching_panels(self):
        self.assertEqual(set(ORDER), set(COMPARISONS))
        for key in ORDER:
            self.assertIn(f'#{key}:checked~section .s-{key}', self.page)
            self.assertEqual(self.page.count(f'class="switch s-{key}"'), 3)
            for name in SECTIONS:
                self.assertIn(f'id="{name}-{key}"', self.page)
            self.assertEqual(self.page.count(f'<h3 class="section-title">{label(key)}</h3>'),3)
            target = " ".join(f"{name}-{key}" for name in SECTIONS)
            self.assertIn(f'aria-controls="{target}"', self.page)

    def test_effects_reconcile_with_table(self):
        for key, (first, _) in COMPARISONS.items():
            panel = self.page.split(f'id="influence-{key}"',1)[1].split("</details>",1)[0]
            rows = re.findall(r'<tr><th scope="row">[^<]+</th>(.*?)</tr>', panel)
            for code, row in zip(STUDIES, rows, strict=True):
                info = self.data[code]
                cols = re.findall("<td>([^<]+)</td>",row)
                self.assertEqual(cols[0],f'{info["pairs"]:,}')
                if first == "adaptive" and info["status"] == "fallback_only":
                    self.assertEqual(cols[2:],["—"]*6)
                else:
                    d = info["contrasts"][key]
                    self.assertEqual(cols[2:], [signed(d[k]) for k in
                        ("delta","equal","largest","rest","low","high")])

    def test_overlap_and_matrix_are_study_specific(self):
        for key,(first,second) in COMPARISONS.items():
            panel = self.page.split(f'id="overlap-{key}"',1)[1].split("</details>",1)[0]
            rows = iter(re.findall(r'<tr><th scope="row">[^<]+</th>(.*?)</tr>', panel))
            for r in self.data.values():
                for b in BANDS:
                    g = r["strata"][b]
                    cols = re.findall("<td>([^<]+)</td>",next(rows))
                    self.assertEqual(cols[:2],[b.title(), f'{g["pairs"]:,}'])
                    pts = g["points"][first] - g["points"][second]
                    if not g["pairs"] or (r["status"] == "fallback_only" and first == "adaptive"):
                        self.assertEqual(cols[3:],["—"]*3)
                    else:
                        self.assertEqual(cols[-1],signed(pts/g["pairs"]))
            self.assertIsNone(next(rows,None))
            grid = self.page.split(f'id="associations-{key}"',1)[1].split("</table>",1)[0]
            cells = re.findall(r'<span class="heat"[^>]+>([^<]+)</span>',grid)
            expected = [signed(r["associations"][key][metric]["rho"],2)
                        for metric in METRICS for r in self.data.values() if r["sites"] is not None]
            self.assertEqual(cells,expected)
