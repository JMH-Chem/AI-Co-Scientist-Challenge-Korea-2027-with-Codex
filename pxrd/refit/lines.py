"""Generate precise Bragg lines for small candidate sets after sparse retrieval."""

import numpy as np
import pxrd_cpu

from pxrd.library import decode


def inputs(db, row):
    record = db.execute(
        "select numbers,positions,cell from systems where id=?", (int(row) + 1,)
    ).fetchone()
    if record is None:
        raise KeyError(row)
    z, xyz, cell = decode(record)
    frac = xyz @ np.linalg.inv(cell)
    return z.astype("u1").tobytes(), (frac % 1).tobytes(), cell.tobytes()


def lines(db, row, margin=0.0):
    return pxrd_cpu.bragg(*inputs(db, row), margin)
