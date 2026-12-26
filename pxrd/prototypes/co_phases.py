"""Try a different set of known phases before inferring one unknown structure.

The evidence is the original, input-only search log. The alternative public
parents must be witnessed by a small, fixed part of this log at export time.
"""

from collections import Counter, defaultdict
from itertools import combinations

import numpy as np

from pxrd.library import SYMBOL
from pxrd.refit.fit import positive

KEEP = 6


def witnesses(log):
    # Preserve the order in the frozen retrieval rather than re-ranking with
    # any data external to this diffraction measurement.
    seen = set()
    for depth, level in enumerate(log["levels"], 1):
        for values in [level["rows"], *log["shortlist"][depth - 1][:KEEP]]:
            rows = tuple(sorted(values))
            if (
                not 1 <= depth <= 4
                or len(rows) != depth
                or len(set(rows)) != depth
                or min(rows) < 0
            ):
                raise ValueError("invalid public search group")
            if rows not in seen:
                seen.add(rows)
                yield rows


def validate(model, original, evidence=None):
    parents = model["parents"]
    if len(set(parents)) != len(parents) or len(parents) > 3 or any(i < 0 for i in parents):
        raise ValueError("invalid co-phases")
    if "witness" not in model:
        if not set(parents) < set(original):
            raise ValueError("public phases not in the original prediction")
        return
    if evidence is None:
        raise ValueError("a co-phase change requires the original retrieval log")
    candidate = tuple(model["witness"])
    if (
        not parents
        or not set(parents) <= set(candidate)
        or len(candidate) - len(parents) > 1
        or candidate not in witnesses(evidence)
        or list(original) != evidence["levels"][len(original) - 1]["rows"]
    ):
        raise ValueError("public co-phases unsupported by the retrieval log")


def hypotheses(groups, elements, symbols, done):
    """Return alternative public parents and votes for the omitted chemistry."""
    proposals = defaultdict(Counter)
    for group in groups:
        for size in (len(group) - 1, len(group)):
            if size not in (1, 2, 3):
                continue
            for parents in combinations(group, size):
                fixed = frozenset().union(*(symbols[r] for r in parents))
                gap = frozenset(elements - fixed)
                if len(gap) > 4:
                    continue
                omitted = frozenset().union(*(symbols[r] for r in group if r not in parents))
                options = [gap, gap | omitted]
                if gap and "O" in fixed:
                    options.append(gap | {"O"})
                for support in dict.fromkeys(options):
                    if not 1 <= len(support) <= 4 or (parents, support) in done:
                        continue
                    proposals[parents][support] += 1
    return proposals


def rank_partners(scan, shape, proposals):
    """Fit nonnegative public amplitudes, retaining two groups per depth."""
    if not proposals:
        return []
    available = sorted({row for members in proposals for row in members})
    design = scan.full.project(scan.design(available, shape))
    matrix = dict(zip(available, design))
    by_size = defaultdict(list)
    for parents, options in proposals.items():
        cols = np.stack([matrix[row] for row in parents])
        amps = positive(cols, scan.whiten)
        if not np.all(amps > 0):
            continue
        reduction = float(amps @ (cols @ scan.whiten))
        choices = sorted(options, key=lambda v: (-options[v], len(v), sorted(v)))
        by_size[len(parents)].append((-reduction, parents, choices))
    outputs = []
    for size in sorted(by_size):
        for index, (_, group, choices) in enumerate(sorted(by_size[size])[:2]):
            outputs.extend((group, support) for support in choices[: 2 - index])
    return outputs


def plan(scan, shape, log, elements, symbols, done, *, changed_from=None):
    groups = list(witnesses(log))
    for row in sorted(set().union(*groups) - symbols.keys()):
        entry = scan.db.execute("select numbers from systems where id=?", (row + 1,)).fetchone()
        if entry is None:
            raise ValueError("missing public row")
        support = frozenset(SYMBOL[i] for i in np.frombuffer(entry[0], "<i4"))
        if not support or not support <= elements:
            raise ValueError("inadmissible public chemistry")
        symbols[row] = support
    proposals = hypotheses(groups, elements, symbols, done)
    if changed_from is not None:
        original = set(changed_from)
        if len(original) != len(changed_from) or not 2 <= len(original) <= 4:
            raise ValueError("a new public co-phase requires a multi-phase baseline")
        # Filter before truncation, so unchanged parents cannot consume the budget.
        proposals = {
            parents: options
            for parents, options in proposals.items()
            if len(parents) == len(original) - 1 and set(parents) - original
        }
    for parents, support in rank_partners(scan, shape, proposals):
        witness = next(
            g for g in groups if len(g) - len(parents) in (0, 1) and set(parents) <= set(g)
        )
        yield parents, support, witness
