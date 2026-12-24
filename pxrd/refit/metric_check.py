"""Diagnostic with supplied structure and isotropic starting point, no count prediction."""

import argparse
import json

import numpy as np

from pxrd.expand.precompute import init
from pxrd.library import connect
from pxrd.refit.fit import Scan, normalized
from pxrd.refit.lines import lines
from pxrd.refit.metric import calculated, load_metric, optimize, project
from pxrd.refit.profile import Shape
from pxrd.refit.strain import Conditional


def check(db, row, rng):
    model = load_metric(db, row)
    if model is None or not 1 <= len(model.peaks) <= 1000:
        return None
    h = Shape(True, 0.091)
    scale = rng.uniform(-0.015, 0.015)
    p = model.start(scale)
    y0 = calculated(model.values(model.start(0)), h)
    ref = calculated(lines(db, row), h)
    error = np.linalg.norm(normalized(y0) - normalized(ref))
    noise = rng.normal(size=len(p) - 1)
    p[1:] = normalized(noise) * rng.uniform(0.001, 0.012)
    yy = calculated(model.values(p), h)
    scan = Scan(0.035 + yy / yy.max(), None)
    scan.counts = 1000
    co = Conditional(scan, (), h)
    result = optimize(co, model, scale)

    def similarity(v):
        x = normalized(project(co, calculated(model.values(v), h)))
        return x @ normalized(co.resid)

    return [error, similarity(model.start(scale)), similarity(result)]


def main(size, seed):
    init()
    db = connect()
    rng = np.random.default_rng(seed)
    pool = db.execute("select max(id) from systems").fetchone()[0]
    sample = rng.choice(pool, size, replace=False)
    values = [v for i in sample if (v := check(db, int(i), rng)) is not None]
    if not values:
        raise ValueError("no testable anisotropic examples")
    a = np.array(values)
    print(
        json.dumps(
            dict(
                sampled=size,
                eligible=len(a),
                median_before=float(np.median(a[:, 1])),
                median_after=float(np.median(a[:, 2])),
                original_mismatch=float(a[:, 0].max()),
                above_099=int(np.sum(a[:, 2] > 0.99)),
                above_099999=int(np.sum(a[:, 2] > 0.99999)),
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=50)
    parser.add_argument("--size", type=int, default=350)
    a = parser.parse_args()
    main(a.size, a.seed)
