"""Frozen UCSC Xena inputs. Only fetch() initiates network access."""

from concurrent.futures import ThreadPoolExecutor
import hashlib
from http.client import HTTPException
import json
import os
from pathlib import Path
import re
import stat
from time import sleep
from urllib.error import HTTPError
from urllib.parse import urlsplit
from urllib.request import HTTPRedirectHandler, build_opener

from .. import ROOT, check

PROJECTS = ("LUAD", "COAD", "READ", "PRAD", "OV", "PAAD")
_BASE = "https://gdc.xenahubs.net/download/"
_DIGEST = "6318127551438e01f98e8f0b22a0f9d5f8fcc2883dc6853199d78e876ee011ca"
_ERROR = "Invalid series inputs. Check the source files against series/inputs.json."


def _names(code):
    check(code in PROJECTS, "Unknown series project.")
    return tuple(f"TCGA-{code}.{table}.tsv.{ext}"
                 for table in ("clinical", "somaticmutation_wxs") for ext in ("gz", "json"))


def sources():
    """Read the pinned catalog once per call and allow only the expected public URLs."""
    raw = (ROOT / "series" / "inputs.json").read_bytes()
    check(hashlib.sha256(raw).hexdigest() == _DIGEST, "Unexpected series catalog.")
    catalog = json.loads(raw)
    check(set(catalog) == {name for code in PROJECTS for name in _names(code)}
          and all(record["url"] == _BASE + name for name, record in catalog.items()),
          "Unexpected series source.")
    return catalog


def _verify(raw, record):
    check(len(raw) == record["bytes"] and hashlib.sha256(raw).hexdigest() == record["sha256"],
          _ERROR)
    return raw


def _crosscheck(data, code):
    _, phenotype, _, calls = _names(code)
    # These pinned clinical sidecars end with a trailing comma. Repair only
    # the in-memory JSON view after verifying the exact original bytes.
    meta = json.loads(re.sub(rb",\s*}\s*\Z", b"}", data[phenotype]))
    wxs = json.loads(data[calls])
    check(meta["type"] == "clinicalMatrix" and wxs["type"] == "mutationVector"
          and wxs["assembly"] == "hg38" and meta["cohort"] == wxs["cohort"]
          and wxs["cohort"].endswith(f"({code})"), "Unexpected project or assembly.")


def _external(path):
    folder = Path(path).absolute()
    check(not any(p.is_symlink() for p in (folder, *folder.parents))
          and not folder.resolve().is_relative_to(ROOT), "Use an external folder without links.")
    return folder


def read_project(folder, code):
    """Allow complete project groups only. Read and verify the selected group's four files."""
    names = _names(code)
    catalog = sources()
    try:
        folder = _external(folder)
        items = {p.name for p in folder.iterdir()}
        check(set(names) <= items <= catalog.keys(), _ERROR)
        for project in PROJECTS:
            group = set(_names(project))
            check(not items.intersection(group) or group <= items, _ERROR)
        data = {}
        for name in sorted(items):
            path, record = folder / name, catalog[name]
            info = path.lstat()
            check(stat.S_ISREG(info.st_mode) and info.st_nlink == 1
                  and info.st_size == record["bytes"], _ERROR)
            if name in names:
                with path.open("rb") as stream:
                    check(os.path.samestat(info, os.fstat(stream.fileno())), _ERROR)
                    data[name] = _verify(stream.read(record["bytes"] + 1), record)
        _crosscheck(data, code)
        return data
    except (OSError, RuntimeError):
        raise ValueError(_ERROR) from None


class _XenaRedirect(HTTPRedirectHandler):
    """Accept a single HTTPS redirect to the same object on the Xena GDC bucket."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        current, target = urlsplit(req.full_url), urlsplit(newurl)
        check(current.scheme == target.scheme == "https" and current.netloc == "gdc.xenahubs.net"
              and target.netloc == "gdc-hub.s3.amazonaws.com" and target.path == current.path
              and not target.fragment, "Unexpected data provider redirect.")
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def _download(record):
    # Retry only from the public catalog URL. Keep temporary query strings
    # and network exception details out of console output.
    client = build_opener(_XenaRedirect())
    for delay in (0, 1, 3):
        if delay:
            sleep(delay)
        try:
            with client.open(record["url"], timeout=60) as response:
                check(response.status == 200, "Unexpected data provider response.")
                body = response.read(record["bytes"] + 1)
        except HTTPError as error:
            error.close()
            if error.code in (408, 429, 500, 502, 503, 504):
                continue
            break
        except (OSError, HTTPException):
            continue
        except ValueError:
            break
        return _verify(body, record)
    raise ValueError("Series download failed. Check connectivity or supply the pinned files locally.")


def fetch(path):
    """Fetch the full pinned series into a new external directory."""
    target = _external(path)
    check(not target.exists(), "Choose a new destination for the series inputs.")
    catalog = sources()
    with ThreadPoolExecutor(max_workers=4) as pool:
        data = dict(zip(catalog, pool.map(_download, catalog.values()), strict=True))
    for code in PROJECTS:
        _crosscheck(data, code)
    try:
        target.mkdir(mode=0o700, parents=True)
        for name, body in data.items():
            with (target / name).open("xb") as stream:
                stream.write(body)
    except OSError:
        raise ValueError("Could not save all inputs. Check disk space and use a new folder.") from None
