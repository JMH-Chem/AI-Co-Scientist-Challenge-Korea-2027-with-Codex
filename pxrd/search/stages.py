"""Reconstruct predictions from ordered beam finalists. Never load a reference CIF."""

import json
from pathlib import Path

from pxrd.search.beam import State


def beams():
    rows = {}
    with open("beam.jsonl") as f:
        for line in f:
            sid, depths = json.loads(line)
            assert sid not in rows
            rows[sid] = [
                [
                    State(tuple(r), tuple(w), loss, miss, overlap)
                    for r, w, loss, miss, overlap in depth
                ]
                for depth in depths
            ]
    return rows


def submit(name, states):
    from pxrd.select import write_submission

    chosen = {s: [j + 1 for j in state.rows] for s, state in states.items()}
    write_submission(name, chosen)


def fixed():
    direct = json.loads(Path("runs/pursuit/predictions.json").read_text())
    candidates = beams()
    assert candidates.keys() == direct.keys()
    submit("beam", {sid: candidates[sid][len(row) - 1][0] for sid, row in direct.items()})


if __name__ == "__main__":
    fixed()
