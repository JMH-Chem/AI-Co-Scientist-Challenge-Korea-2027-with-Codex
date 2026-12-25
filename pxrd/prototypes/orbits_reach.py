"""Check additional axial basis hits after the symmetry-only catalogue is fixed."""

from pathlib import Path

from pymatgen.core import Structure

from pxrd.prototypes import cells, metric_reach, motif_reach, orbits, variants


def record(stats, previous, ordinary, extra):
    stats["already"] += int(previous)
    for label, hit in (("baseline", ordinary), ("orbits", extra)):
        stats[label] += int(hit)
        stats[label + "_other"] += int(hit and not previous)
    stats["new"] += int(extra and not ordinary)
    stats["new_other"] += int(extra and not ordinary and not previous)


class Reach:
    def __init__(self):
        self.banks = None

    def __call__(self, co, model, tag, edges, target, stats):
        if tag == "ortho":
            return
        if self.banks is None:
            cells.initialize(Path("axis-templates.json"))
            extra = variants.libraries(Path("variants.json"))
            generated = orbits.libraries(Path("orbits.json"))
            self.banks = (cells.library, extra[0].library, generated[0].library)
        support = frozenset(model["elements"])
        proposals = [cells.proposals(co, support, bank) for bank in self.banks]
        previous = motif_reach.MATCHER.fit(target, Structure.from_str(model["cif"], fmt="cif"))
        hits = [
            any(motif_reach.match(target, m, c) and m.plausible(c) for m, c in group)
            for group in proposals
        ]
        record(stats, previous, any(hits[:2]), hits[2])


if __name__ == "__main__":
    metric_reach.main(Reach())
