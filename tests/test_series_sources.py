"""Check series acquisition offline using fabricated files and in-memory responses."""

import hashlib
import io
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from urllib.error import HTTPError
from urllib.request import Request

from genedock.series import sources


def fixture(code):
    cohort = b'"cohort": "Study (' + code.encode("ascii") + b')"'
    clinical = b'{"type":"clinicalMatrix",' + cohort + b',\n}'
    wxs = b'{"type":"mutationVector","assembly":"hg38",' + cohort + b'}'
    return dict(zip(sources._names(code), (b"clinical", clinical, b"variants", wxs), strict=True))


def catalog(data):
    return {name: {"bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest(),
                   "url": sources._BASE + name} for name, raw in data.items()}


class SeriesSources(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.folder = self.root / "series-test"

    def test_catalog_and_digest(self):
        items = sources.sources()
        self.assertEqual(len(items), 24)
        for name, entry in items.items():
            self.assertEqual(entry["url"], "https://gdc.xenahubs.net/download/" + name)
            self.assertGreater(entry["bytes"], 0)
            self.assertRegex(entry["sha256"], r"^[a-f0-9]{64}$")
        with patch.object(Path, "read_bytes", return_value=b"{}"), self.assertRaises(ValueError):
            sources.sources()

    def test_complete_groups_only_and_untouched_sidecars(self):
        data = fixture("OV")
        other = fixture("READ")
        self.folder.mkdir()
        for name, raw in data.items():
            (self.folder / name).write_bytes(raw)
        with patch.object(sources, "sources", return_value=catalog(data | other)):
            read = sources.read_project
            self.assertEqual(read(self.folder, "OV"), data)
            for code in ("READ", "BRCA", "../OV"):
                with self.assertRaises(ValueError):
                    read(self.folder, code)
            for name, raw in other.items():
                (self.folder / name).write_bytes(raw)
                if name != list(other)[-1]:
                    with self.assertRaises(ValueError):
                        read(self.folder, "OV")
            self.assertEqual(read(self.folder, "OV"), data)
            self.assertEqual(read(self.folder, "READ"), other)
            (self.folder / "unexpected").touch()
            with self.assertRaises(ValueError):
                read(self.folder, "OV")

    def test_changed_source_link_and_path_checks(self):
        data = fixture("LUAD")
        self.folder.mkdir()
        for name, raw in data.items():
            (self.folder / name).write_bytes(raw)
        with patch.object(sources, "sources", return_value=catalog(data)):
            with patch.object(sources, "ROOT", self.root), self.assertRaises(ValueError):
                sources.read_project(self.folder, "LUAD")
            path = self.folder / next(iter(data))
            path.write_bytes(b"x" * path.stat().st_size)
            with self.assertRaises(ValueError):
                sources.read_project(self.folder, "LUAD")
            path.write_bytes(data[path.name])
            outside = path.rename(self.root / "outside")
            for link in (path.hardlink_to, path.symlink_to):
                try:
                    link(outside)
                except (OSError, NotImplementedError):
                    self.skipTest("Links unavailable")
                with self.assertRaises(ValueError):
                    sources.read_project(self.folder, "LUAD")
                path.unlink()

    def test_metadata_agreement(self):
        data = fixture("PRAD")
        _, clinical, _, wxs = sources._names("PRAD")
        for key, old, new in ((clinical, b"PRAD", b"PAAD"), (wxs, b"hg38", b"hg19")):
            with self.assertRaises(ValueError):
                sources._crosscheck(data | {key: data[key].replace(old, new)}, "PRAD")

    def test_only_one_redirect_to_matching_bucket_object(self):
        redirect = sources._XenaRedirect().redirect_request
        req = Request(sources._BASE + sources._names("COAD")[0])
        url = req.full_url.replace("gdc.xenahubs.net", "gdc-hub.s3.amazonaws.com")
        first = redirect(req, None, 302, "", {}, url + "?temporary=value")
        for start, end in ((first, url), (req, url.replace("https:", "http:")),
                           (req, url.replace("COAD", "READ")), (req, req.full_url),
                           (req, url.replace(".com/", ".com.invalid/"))):
            with self.assertRaises(ValueError):
                redirect(start, None, 302, "", {}, end)

    @patch.object(sources, "sleep")
    @patch.object(sources, "build_opener")
    def test_retry_and_reject_bad_download(self, opener, sleep):
        data = fixture("PAAD")
        name = next(iter(data))
        record = catalog(data)[name]
        client = opener.return_value
        response = io.BytesIO(data[name])
        response.status = 200
        client.open.side_effect = [TimeoutError(), response]
        self.assertEqual(sources._download(record), data[name])
        self.assertEqual(client.open.call_count, 2)
        sleep.assert_called_once()
        bad = io.BytesIO(data[name] + b"x")
        bad.status = 200
        client.open.side_effect = [bad]
        with self.assertRaises(ValueError):
            sources._download(record)
        client.open.side_effect = HTTPError(record["url"] + "?temporary", 404, "temporary", {}, None)
        with self.assertRaises(ValueError) as exc:
            sources._download(record)
        self.assertNotIn("temporary", str(exc.exception))

    def test_fetch_verifies_before_creating_folder_and_refuses_overwrite(self):
        data = {}
        for code in sources.PROJECTS:
            data.update(fixture(code))
        with patch.object(sources, "sources", return_value=catalog(data)):
            with patch.object(sources, "_download", side_effect=ValueError("failed")):
                with self.assertRaises(ValueError):
                    sources.fetch(self.folder)
            self.assertFalse(self.folder.exists())
            with patch.object(sources, "_download", side_effect=lambda r: data[r["url"].split("/")[-1]]):
                sources.fetch(self.folder)
            self.assertEqual({p.name: p.read_bytes() for p in self.folder.iterdir()}, data)
            with patch.object(sources, "_download") as download, self.assertRaises(ValueError):
                sources.fetch(self.folder)
            download.assert_not_called()
