"""One deterministic fictitious cohort for exercising every project route."""

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy import sparse

from ..cohort import Graph
from ..network import Layer
from .analysis import evaluate, prepare
from .inputs import read_inputs, seal
from .workspace import definition, write_new


def fixture(code):
    """Generate anonymous dummy columns and an artificial graph, independent of project."""
    rng = np.random.default_rng(731)
    n = 160
    labels = np.concatenate([rng.permutation(np.tile([0, 1], 16)) for _ in range(5)])
    common = 12
    size = common + n + n // 2
    columns = np.arange(size)
    symbols = {f"DEMO{j:04d}": j for j in columns}
    memberships = sparse.csr_matrix((np.ones(size), (columns, columns % 14)),
                                    shape=(size, 14))
    memberships = (memberships @ sparse.diags(1 / memberships.sum(0).A1)).tocsr()

    def chain(step):
        return Layer(size, columns[:-step], columns[step:], np.ones(size - step))

    network = Graph(chain(1), chain(7), symbols, memberships)
    people = ["person_id,project,site,label"]
    hits = ["person_id,gene"]
    for i in range(n):
        pid = f"P{i + 1:06d}"
        label = int(labels[i])
        people.append(f"{pid},{code},S{i // 32 + 1:03d},{label}")
        chosen = set(np.flatnonzero(rng.random(common) < 0.3))
        chosen.add(int(rng.integers(common)))
        if rng.random() < .30:
            chosen.add(label)
        chosen.add(common + i)
        if i % 4:
            chosen.add(common + n + i % (n // 2))
        hits.extend(f"{pid},DEMO{j:04d}" for j in sorted(chosen))
    return network, {
        "study.json": definition(code, endpoint="Synthetic group", positive="One", negative="Zero"),
        "participants.csv": "\n".join(people) + "\n",
        "hits.csv": "\n".join(hits) + "\n",
    }


def demo(code):
    network, files = fixture(code)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp).resolve() / "example"
        write_new(folder, files)
        seal(folder, code)
        people, hits = read_inputs(folder, code)
    return evaluate(prepare(people, hits, network), code, mode="synthetic")
