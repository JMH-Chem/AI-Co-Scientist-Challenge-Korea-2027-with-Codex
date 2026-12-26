"""Pairwise screen diagnostic on a fixed synthetic tuning split only."""

import argparse
from pathlib import Path

from pymatgen.core import Structure

from pxrd.prototypes import cells, metric_reach, motif_reach, ortho, variants, wyckoff


def record(stats, previous, ordinary, extra, name="wyckoff"):
    for label, hit in (("baseline", ordinary), (name, extra)):
        stats[label] += int(hit)
        stats[label + "_other"] += int(hit and not previous)
    stats["new"] += int(extra and not ordinary)
    stats["new_other"] += int(extra and not ordinary and not previous)
    stats["already"] += int(previous)


class Reach:
    def __init__(self, pin, *, name="wyckoff", loader=wyckoff.libraries, include_wyckoff=False):
        self.name = name
        self.loader = loader
        self.include_wyckoff = include_wyckoff
        self.pin = pin
        self.groups = None

    def __call__(self, co, model, tag, edges, target, stats):
        if self.groups is None:
            cells.initialize(Path("axis-templates.json"))
            ortho.initialize(Path("alex.json"))
            extra = variants.libraries(Path("variants.json"))
            public = self.loader(Path(f"{self.name}.json"), self.pin)
            baseline = [extra]
            if self.include_wyckoff:
                baseline.append(wyckoff.libraries(Path("wyckoff.json"), wyckoff.DIGEST))
            self.groups = tuple(
                (primary.library, *(v[i].library for v in baseline), public[i].library)
                for i, primary in enumerate((cells, ortho))
            )
        support = frozenset(model["elements"])
        engine = ortho if tag == "ortho" else cells
        banks = self.groups[int(tag == "ortho")]
        lists = [engine.proposals(co, support, bank) for bank in banks]
        # Only the comparisons below inspect reference contents.
        previous = motif_reach.MATCHER.fit(target, Structure.from_str(model["cif"], fmt="cif"))
        hits = [
            any(motif_reach.match(target, m, c) and m.plausible(c) for m, c in group)
            for group in lists
        ]
        record(stats, previous, any(hits[:-1]), hits[-1], self.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pin")
    parser.add_argument("--symprec", action="store_true")
    args = parser.parse_args()
    if args.symprec:
        from pxrd.prototypes import symprec

        diagnosis = Reach(args.pin, name="symprec", loader=symprec.libraries, include_wyckoff=True)
    else:
        diagnosis = Reach(args.pin)
    metric_reach.main(diagnosis)
