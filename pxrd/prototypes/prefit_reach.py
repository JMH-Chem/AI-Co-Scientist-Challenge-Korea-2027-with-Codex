"""Compare identical geometry lists before and after ranking-only displacements."""

from pathlib import Path

from pymatgen.core import Structure

from pxrd.prototypes import cells, metric_reach, motif_reach, ortho, overlap, prefit, variants


def record(stats, previous, before, after):
    stats["already"] += int(previous)
    for key, hit in (("overlap", before), ("prefit", after)):
        stats[key] += int(hit)
        stats[key + "_other"] += int(hit and not previous)
    stats["extra"] += int(after and not before)
    stats["lost"] += int(before and not after)
    stats["extra_other"] += int(after and not before and not previous)
    stats["lost_other"] += int(before and not after and not previous)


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
        before, after = [], []
        for bank in banks:
            groups = engine.proposals(co, support, bank, limit=overlap.BROAD)
            options, scores = overlap.evaluate(co, groups)
            adjusted = prefit.adjust(co, options, scores)
            stats["credited"] += int((adjusted[:, 0] > scores[:, 0]).sum())
            before.extend(overlap.select(options, scores))
            after.extend(overlap.select(options, adjusted))
        previous = motif_reach.MATCHER.fit(target, Structure.from_str(model["cif"], fmt="cif"))
        hits = [any(motif_reach.match(target, m, c) for m, c in group) for group in (before, after)]
        record(stats, previous, *hits)


if __name__ == "__main__":
    metric_reach.main(Comparison())
