"""V3.7 local regression examples from the V3.6 review, using fictional records."""
import csv
import io
import json
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

from genedock.robustness.local import run as robustness
from genedock.shift.local import run as shift
from genedock.studies.inputs import seal
from genedock.studies.synthetic import fixture
from genedock.studies.workspace import write_new


def rows(files, name):
    return list(csv.DictReader(io.StringIO(files[name + ".csv"])))


def local(files):
    graph, tables = files
    with TemporaryDirectory() as tmp:
        folder = Path(tmp).resolve() / "study"
        write_new(folder, tables)
        seal(folder, "OV")
        notice = io.StringIO()
        with patch("genedock.cohort.graph", return_value=graph), redirect_stdout(notice):
            return shift("OV",folder), robustness("OV",folder), notice.getvalue()


def grouped(sizes, *, excluded=False):
    graph, files = fixture("OV")
    roster = ["person_id,project,site,label"]
    hits = ["person_id,gene"]
    for site, size in enumerate(sizes, 1):
        for j in range(size):
            i = len(roster)
            pid = f"P{i:06d}"
            label = 0 if excluded and site <= 2 else j % 2
            roster.append(f"{pid},OV,S{site:03d},{label}")
            if excluded and site == 1:
                continue
            hits.extend([pid + ",DEMO0001", pid + f",DEMO{i+12:04d}"])
    files["participants.csv"] = "\n".join(roster) + "\n"
    files["hits.csv"] = "\n".join(hits) + "\n"
    return graph, files


class LocalReports(TestCase):
    def test_all_losses_in_one_group_and_private_site_crosswalk(self):
        a,b,_ = local(grouped([20]*10,excluded=True))
        flow = rows(a,"site-flow")
        self.assertEqual(flow,rows(b,"site-flow"))
        self.assertEqual(len({r["site_key"] for r in flow}),10)
        self.assertEqual(flow[0]["no_hits_negative"],"20")
        self.assertEqual(flow[1]["no_partner_negative"],"20")
        for report in (a,b):
            page = report["index.html"]
            self.assertIn("160 of 200 people",page)
            self.assertIn("0 positive and 40 negative",page)
            self.assertIn("8 sites tied",page)
            self.assertNotIn("P000001",page)
            self.assertNotIn("S003",page)
            self.assertEqual(json.loads(report["receipt.json"])["counts"]["pairs"],800)
        self.assertEqual([t["site_key"] for t in rows(a,"sites")],[r["site_key"] for r in flow[2:]])
        self.assertEqual([t["site_key"] for t in rows(b,"splits")],[r["site_key"] for r in flow[1:]])
        self.assertEqual(rows(b,"splits")[0]["test_pairs"],"0")
        self.assertEqual(rows(a,"sites")[0]["pairs"],"100")

    def test_full_fallback_and_tied_sites_survive_renaming(self):
        graph, files = fixture("OV")
        a,b,notice = local((graph,files))
        self.assertIn("fallback",notice)
        self.assertIn("Selection unavailable",a["index.html"])
        self.assertIn("Selection unavailable",b["index.html"])
        for report in (a,b):
            coverage, = rows(report,"coverage")
            self.assertEqual(coverage["supported_pairs"],"0")
            self.assertEqual(coverage["pairs"],"1280")
            self.assertIn("5 sites tied", report["index.html"])
            self.assertTrue(all(t["auroc"]==t["points"]==""
                                for t in rows(report,"scores") if t["model"]=="adaptive"))
        for t in rows(a,"contrasts"):
            self.assertEqual((t["largest"],t["rest"],t["composition"],t["within"]),("",)*4)
            self.assertEqual(t["largest_sites"],"5")
            if t["first"]=="adaptive":
                self.assertTrue(all(t[k]=="" for k in ("delta","fixed_low","fixed_high","equal")))
            else:
                self.assertLessEqual(float(t["largest_low"]),float(t["largest_high"]))
        self.assertTrue(all(t["delta"]==t["fixed_low"]=="" for t in rows(b,"comparisons")))
        self.assertTrue(all(t["largest_site_points"]=="" for t in rows(b,"scores")))
        self.assertTrue(all(t["points_adaptive"]=="" for t in rows(b,"splits")))
        self.assertTrue(all(t["adaptive_reference"]=="" for t in rows(a,"sites")))
        self.assertTrue(all(t["auroc"]==t["points"]==""
                            for t in rows(a,"overlap") if t["method"]=="adaptive"))
        names = {f"S{i:03d}":f"S{6-i:03d}" for i in range(1,6)}
        header,*records = files["participants.csv"].splitlines()
        renamed = [header]
        for record in records:
            person,code,site,label = record.split(",")
            renamed.append(",".join((person,code,names[site],label)))
        files["participants.csv"] = "\n".join(renamed) + "\n"
        x,y,_ = local((graph,files))
        self.assertEqual(a["contrasts.csv"],x["contrasts.csv"])
        self.assertEqual(b["scores.csv"],y["scores.csv"])

    def test_partial_fallback_retains_combined_effects_and_blanks_site_effects(self):
        a,b,_ = local(grouped([31,31,20,20,20,20,18]))
        for report in (a,b):
            self.assertEqual(rows(report,"coverage")[0]["status"],"partial_fallback")
            self.assertIn("Partial fallback",report["index.html"])
        trace = rows(a,"sites")
        self.assertEqual(sum(t["supported"]=="False" for t in trace),2)
        for t in trace:
            self.assertEqual(t["adaptive_reference"]=="",t["supported"]=="False")
        d = next(t for t in rows(a,"contrasts") if t["second"]=="reference")
        e = next(t for t in rows(b,"comparisons") if (t["first"],t["second"])==("adaptive","reference"))
        self.assertEqual(d["largest_available"],"0")
        for key in ("delta","fixed_low","fixed_high"):
            self.assertNotEqual(d[key],"")
            self.assertEqual(d[key],e[key])

    def test_unmapped_and_non_mixed_do_not_collapse(self):
        graph, files = grouped([20]*8)
        files["hits.csv"] = (files["hits.csv"].replace("P000001,DEMO0001","P000001,SYNTHETIC")
                            .replace("P000001,DEMO0013\n","").replace("P000002,DEMO0014\n",""))
        a,b,_ = local((graph,files))
        for report in (a,b):
            first = rows(report,"site-flow")[0]
            self.assertEqual((first["unmapped_only_negative"],first["not_mixed_positive"]),("1","1"))
            self.assertEqual(first["no_hits"],"0")
            self.assertEqual(first["paired_people"],"18")
