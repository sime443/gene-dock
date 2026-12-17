"""Integrity checks for the self-contained V3.7.1 command guide."""

import base64
from hashlib import sha256
from html.parser import HTMLParser
import re
import unittest

from genedock import ROOT
from genedock.studies.catalog import CODES, profile


class Page(HTMLParser):
    def __init__(self):
        super().__init__()
        self.tags = []
        self.options = []
        self.in_option = False

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        self.tags.append((tag, attrs))
        if tag == "option":
            self.options.append([attrs, ""])
            self.in_option = True

    def handle_endtag(self, tag):
        if tag == "option":
            self.in_option = False

    def handle_data(self, data):
        if self.in_option:
            self.options[-1][1] += data


class StartPageTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.text = (ROOT / "START.html").read_text(encoding="utf-8")
        cls.page = Page()
        cls.page.feed(cls.text)
        cls.page.close()

    def test_project_names_and_design_prompts_match_profiles(self):
        options = self.page.options
        self.assertEqual(tuple(attrs["value"] for attrs, _ in options), CODES)
        self.assertEqual([a["value"] for a, _ in options if "selected" in a], ["LUAD"])
        for attrs, label in options:
            code = attrs["value"]
            spec = profile(code)
            self.assertEqual(label, code + " · " + spec["name"])
            self.assertEqual(attrs["data-review"], spec["review"])

    def test_local_destinations_only(self):
        links = {attrs["href"] for tag, attrs in self.page.tags if tag == "a"}
        self.assertEqual(links, {"#guides", "DEMO.html", "CONTRIBUTING.md", "ROADMAP.md",
                                 "docs/architecture.svg", "adaptive/results/index.html", "example/adaptive/index.html",
                                 "robustness/results/index.html", "docs/ROBUSTNESS.md",
                                 "shift/results/index.html", "docs/SHIFT.md",
                                 "audit/results/index.html", "docs/AUDIT.md", "docs/MAF.md", "docs/RECEIPTS.md",
                                 "README.md", "docs/STUDIES.md", "docs/GRAPH.md",
                                 "docs/ADAPTIVE.md", "docs/VALIDATION.md"})
        for target in links:
            if not target.startswith("#"):
                self.assertTrue((ROOT / target).is_file(), target)
        for tag, attrs in self.page.tags:
            self.assertFalse({"src", "srcset", "action", "formaction"}.intersection(attrs))
            self.assertFalse(any(k.startswith("on") for k in attrs))
            self.assertNotIn(tag, ("iframe", "object", "embed", "form", "base"))

    def test_site_differences_are_opt_in_and_report_is_primary(self):
        primary = [a["href"] for tag, a in self.page.tags
                   if tag == "a" and a.get("class") == "primary"]
        self.assertEqual(primary, ["audit/results/index.html"])
        methods = [a for tag, a in self.page.tags if tag == "input" and a.get("name") == "method"]
        self.assertEqual([a["value"] for a in methods], ["fixed", "adaptive", "robustness", "shift"])
        self.assertEqual([a["value"] for a in methods if "checked" in a], ["fixed"])
        self.assertTrue(all(a["type"] == "radio" for a in methods))
        self.assertIn("python -B -m genedock.robustness ", self.text)
        self.assertIn("python -B -m genedock.shift ", self.text)
        self.assertIn("Keep the entire output folder private.", self.text)

    def test_guide_identifies_snapshot_methods_and_limits(self):
        for phrase in ("Open V3.7 report", "V3.6 site report", "check-setup", "verify-run", "private/index.html", "V3.5 robustness report", "V3.4 snapshot",
                       "Site differences", "cannot establish cause", "omit age and clinical intake",
                       "The other three demos use eight", "Site summaries may reveal small groups"):
            self.assertIn(phrase, self.text)

    def test_inline_content_is_pinned(self):
        policies = [a["content"] for tag, a in self.page.tags
                    if tag == "meta" and a.get("http-equiv") == "Content-Security-Policy"]
        self.assertEqual(len(policies), 1)
        self.assertNotIn("unsafe-", policies[0])
        directives = dict(part.strip().split(" ", 1) for part in policies[0].split(";"))
        for key in ("default-src", "connect-src", "form-action", "base-uri"):
            self.assertEqual(directives[key], "'none'")
        for kind in ("style", "script"):
            blocks = re.findall(f"<{kind}>(.*?)</{kind}>", self.text, flags=re.DOTALL)
            self.assertEqual(len(blocks), 1)
            digest = base64.b64encode(sha256(blocks[0].encode()).digest()).decode()
            self.assertEqual(directives[kind + "-src"], "'sha256-" + digest + "'")
