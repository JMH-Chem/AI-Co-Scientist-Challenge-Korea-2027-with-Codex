"""Compare transformed and ordinary screens on the pinned synthetic tuning draw.

The hidden crystal class restricts this diagnostic to the corresponding
family. Only the caller compares structures. Neither tag, true metric,
chemical formula nor row-level result is retained by the screen.
"""

from pathlib import Path

from pymatgen.core import Structure

from pxrd.prototypes import cells, metric_reach, motif_reach, ortho, variants


def proposals(co, support, engine, banks, *, root):
    return [
        trial
        for library in banks
        for trial in engine.proposals(co, support, library, peak_limit=10, root=root)
    ]


def record(stats, previous, ordinary, transformed):
    stats["already"] += int(previous)
    for key, hit in (("ordinary", ordinary), ("root", transformed)):
        stats[key] += int(hit)
        stats[key + "_other"] += int(hit and not previous)
    stats["extra"] += int(transformed and not ordinary)
    stats["lost"] += int(ordinary and not transformed)
    stats["extra_other"] += int(transformed and not ordinary and not previous)
    stats["lost_other"] += int(ordinary and not transformed and not previous)


class Comparison:
    def __init__(self):
        self.banks = None

    def __call__(self, co, model, tag, edges, target, stats):
        if self.banks is None:
            cells.initialize(Path("axis-templates.json"))
            ortho.initialize(Path("alex.json"))
            extra = variants.libraries(Path("variants.json"))
            self.banks = ((cells.library, extra[0].library), (ortho.library, extra[1].library))
        support = frozenset(model["elements"])
        engine = ortho if tag == "ortho" else cells
        banks = self.banks[int(tag == "ortho")]
        guesses = [proposals(co, support, engine, banks, root=r) for r in (False, True)]
        previous = motif_reach.MATCHER.fit(target, Structure.from_str(model["cif"], fmt="cif"))
        hits = [
            any(motif_reach.match(target, m, c) and m.plausible(c) for m, c in options)
            for options in guesses
        ]
        record(stats, previous, *hits)


if __name__ == "__main__":
    metric_reach.main(Comparison())
