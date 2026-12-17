"""Create new external study and report directories, without replacing existing files."""

import json
from pathlib import Path

from .. import check, destination
from .catalog import profile


def write_new(folder, files):
    """All filenames are fixed by the program. Remove incomplete exports on failure."""
    out = destination(folder)
    out.mkdir(parents=True, mode=0o700)
    written = []
    try:
        for name, text in files.items():
            check(Path(name).name == name, "Invalid output name.")
            item = out / name
            with item.open("xb") as stream:
                written.append(item)
                stream.write(text.encode("utf-8"))
    except BaseException:
        for path in written:
            path.unlink(missing_ok=True)
        out.rmdir()
        raise


def definition(code, *, endpoint="", positive="", negative=""):
    profile(code)
    template = dict(schema=1, project=code, endpoint=endpoint, positive=positive, negative=negative,
                    participants_sha256="", hits_sha256="", definition_sha256="")
    return json.dumps(template, indent=2, ensure_ascii=True) + "\n"


def initialize(code, folder):
    write_new(folder, {
        "study.json": definition(code),
        "participants.csv": "person_id,project,site,label\n",
        "hits.csv": "person_id,gene\n",
    })
