"""Exercise the public walkthrough against fresh fictional output, offline."""

import base64
import csv
import hashlib
from html.parser import HTMLParser
import io
import re
import unittest
from xml.etree import ElementTree

from genedock import ROOT
from genedock.shift.local import run


class WalkthroughTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.page = (ROOT / "DEMO.html").read_text(encoding="utf-8")
        data = run("OV")
        def rows(name):
            return list(csv.DictReader(io.StringIO(data[name + ".csv"])))
        cls.sites = rows("sites")
        cls.coverage, = rows("coverage")
        cls.scores = {r["model"]: float(r["points"]) for r in rows("scores")}

    def test_totals_and_model_choices(self):
        self.assertEqual(self.coverage["people"], "160")
        self.assertEqual(self.coverage["sites"], "8")
        self.assertEqual(self.coverage["supported_pairs"], "766")
        self.assertIn("160 fictional profiles", self.page)
        for model in ("adaptive", "reference"):
            self.assertIn(f"{model.title()}<b>{self.scores[model]:g}</b><small>of 766 points", self.page)
        different = [s["scoring_site"] for s in self.sites if s["adaptive"] != s["reference"]]
        self.assertEqual(different, ["5", "6"])

    def test_each_visible_site(self):
        table = re.findall(r'<tr id="row(\d+)".*?</th><td>(\d+)</td>.*?<td>([^<]+)</td></tr>', self.page)
        expected = [(s["scoring_site"], s["pairs"], float(s["net_adaptive_reference"])) for s in self.sites]
        self.assertEqual([(i, n, float(d.replace("−", "-"))) for i,n,d in table], expected)

    def test_fixed_prediction_omissions(self):
        panels = re.findall(r'<section class="result (\w+)" data-omit="(\d+)"(.*?)</section>', self.page, re.S)
        self.assertEqual([(k, n) for k,n,_ in panels], [("all","0"), ("omit5","5"), ("omit6","6")])
        for key, omit, block in panels:
            sites = [s for s in self.sites if s["scoring_site"] != omit]
            pairs = sum(int(s["pairs"]) for s in sites)
            change = sum(float(s["net_adaptive_reference"]) for s in sites)
            actual = block.replace("−", "-")
            self.assertIn(f"{pairs} pairs · {len(sites)} sites", actual)
            self.assertIn(f"{change:+g} ÷ {pairs} ≈ {change / pairs:+.5f}", actual)
            self.assertIn(f'id="{key}"', self.page)
            self.assertIn(f'for="{key}"', self.page)
            self.assertIn(f'#{key}:checked~.grid .{key}', self.page)

    def test_self_contained_demo_and_pinned_style(self):
        tags = []
        parser = HTMLParser()
        parser.handle_starttag = lambda tag, attrs: tags.append((tag, dict(attrs)))
        parser.feed(self.page)
        parser.close()
        for tag, attrs in tags:
            self.assertNotIn(tag, {"script", "iframe", "form", "object", "embed", "base", "link"})
            self.assertFalse({"src", "href", "srcset", "action", "formaction"}.intersection(attrs))
            self.assertFalse(any(name.startswith("on") for name in attrs))
        css, = re.findall(r"<style>(.*?)</style>", self.page, re.S)
        digest = base64.b64encode(hashlib.sha256(css.encode()).digest()).decode()
        policy, = [a["content"] for t,a in tags if a.get("http-equiv") == "Content-Security-Policy"]
        for directive in ("default-src 'none'", "connect-src 'none'", f"style-src 'sha256-{digest}'"):
            self.assertIn(directive, policy.split("; "))
        self.assertNotIn("unsafe-", policy)

    def test_accessible_static_diagram(self):
        svg = ElementTree.parse(ROOT / "docs" / "architecture.svg").getroot()
        names = set()
        for element in svg.iter():
            names.add(element.tag.split("}")[-1])
            self.assertFalse(any(k.endswith("href") or k.startswith("on") for k in element.attrib))
        self.assertTrue({"title", "desc"}.issubset(names))
        self.assertFalse({"script", "image", "metadata", "foreignObject"}.intersection(names))

    def test_relative_document_links(self):
        for doc in (list(ROOT.glob("*.md")) + list((ROOT / "docs").glob("*.md"))
                    + list((ROOT / ".github").rglob("*.md")) + [ROOT / "studies/README.md"]):
            for link in re.findall(r"\]\(([^)]+)\)", doc.read_text(encoding="utf-8")):
                if link.startswith(("https://", "http://")):
                    continue
                target, _, anchor = link.partition("#")
                path = (doc.parent / target).resolve() if target else doc
                with self.subTest(doc=doc.name, link=link):
                    self.assertTrue(path.is_relative_to(ROOT) and path.exists())
                    if anchor and path.suffix == ".md":
                        titles = re.findall(r"^#+ (.+)$", path.read_text(encoding="utf-8"), re.M)
                        self.assertIn(anchor, [s.lower().replace(" ", "-") for s in titles])
