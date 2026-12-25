"""Compare raw, broadened and profile-selected lists on the tuning screen."""

from pathlib import Path

from pymatgen.core import Structure

from pxrd.prototypes import cells, metric_reach, motif_reach, ortho, overlap, variants


def record(stats, previous, ordinary, broad, reduced):
    if (ordinary or reduced) and not broad:
        raise ValueError("match absent from the expanded candidate set")
    stats["already"] += int(previous)
    for key, hit in (("ordinary", ordinary), ("broad", broad), ("overlap", reduced)):
        stats[key] += int(hit)
        stats[key + "_other"] += int(hit and not previous)
    stats["extra"] += int(reduced and not ordinary)
    stats["lost"] += int(ordinary and not reduced)
    stats["extra_other"] += int(reduced and not ordinary and not previous)
    stats["lost_other"] += int(ordinary and not reduced and not previous)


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
        ordinary, broad, reduced = [], [], []
        for bank in banks:
            ordinary.extend(engine.proposals(co, support, bank))
            group = engine.proposals(co, support, bank, limit=overlap.BROAD)
            broad.extend(group)
            reduced.extend(overlap.shortlist(co, group))
        previous = motif_reach.MATCHER.fit(target, Structure.from_str(model["cif"], fmt="cif"))
        hits = [
            any(motif_reach.match(target, m, c) and m.plausible(c) for m, c in options)
            for options in (ordinary, broad, reduced)
        ]
        record(stats, previous, *hits)


if __name__ == "__main__":
    metric_reach.main(Comparison())
