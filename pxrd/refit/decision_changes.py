"""Aggregate changes to already graded single-phase replacements.

This is a post-score audit. Only eligible, registered forecasts are opened.
No original reference structures, formula labels, sample keys, individual
correctness marks or alternative selections appear in the output.
"""

import argparse
import hashlib
from collections import Counter
from pathlib import Path

from pxrd.refit import changes, lineup, report

EARLIER = "f71b68d6ec3563bdeb9d00e2b9f1f9de025b4f914d8a4299ce58214845cf3a18"
BANDS = {
    "j": "235d2882e57accd3963c4735550e1f60db8d96d94a64195232cad7568ed730dd",
    "n": "f83b391358caa76b528d216e3d883583f19e0a09ca40bfae7f09c39275b515f7",
}
PARTS = {
    "ENSEMBLE": ("REPLACE", "TILT"),
    "BRANCHES": ("FINE", "ENSEMBLE"),
    "ROUTED": ("BRANCHES", "SYMPREC"),
}


def transition(before, after):
    """A return value of None means an entirely unchanged export and mark."""
    a, old = before
    b, new = after
    if type(old) is not bool or type(new) is not bool:
        raise ValueError("expected binary marks")
    if len(a) != len(b) or not 1 <= len(a) <= 4:
        raise ValueError("phase count changed")
    removed = (Counter(a) - Counter(b)).total()
    if not removed:
        if old != new:
            raise ValueError("identical structures with inconsistent scores")
        return None
    if removed != 1:
        raise ValueError("changed more than one phase")
    if old:
        return "kept" if new else "loss"
    return "gain" if new else "miss"


def effects(before, after):
    if before.keys() != after.keys():
        raise ValueError("different observation sets")
    rows = Counter()
    by_count = {k: Counter() for k in range(1, 5)}
    changed = {}
    for sid, original in before.items():
        result = transition(original, after[sid])
        if result is not None:
            rows[result] += 1
            by_count[len(original[0])][result] += 1
            changed[sid] = result
    difference = sum(row[1] for row in after.values()) - sum(row[1] for row in before.values())
    if rows["gain"] - rows["loss"] != difference:
        raise ValueError("inconsistent paired change")
    return dict(changed=len(changed), shifts=rows, by_submitted_count=by_count), changed


def decomposition(table, method):
    """Match complete forecasts, including the repeated official mark."""
    names = PARTS[method]
    base, final = table["BANDS"], table[method]
    if any(base.keys() != table[arm].keys() for arm in (method, *names)):
        raise ValueError("incomplete component results")
    groups = {}
    for sid, original in base.items():
        picks = [name for name in names if table[name][sid] != original]
        proposed = final[sid]
        state = transition(original, proposed)
        if not picks:
            if state is not None:
                raise ValueError("no component changed")
            continue
        if len(picks) == 2 and method != "ENSEMBLE":
            raise ValueError("changes are not disjoint")
        options = [table[name][sid] for name in picks]
        if state is None or proposed not in options:
            raise ValueError("unmatched forecast or mark")
        if len(picks) == 1:
            group = "only_" + picks[0]
        elif options[0][0] == options[1][0]:
            if options[0][1] != options[1][1]:
                raise ValueError("identical proposals with different marks")
            group = "identical"
        else:
            group = "chose_" + picks[options.index(proposed)]
        row = groups.setdefault(group, Counter())
        row[state] += 1
        if group.startswith("chose_"):
            other = options[1 - options.index(proposed)]
            row["alternative_only"] += int(other[1] and not proposed[1])
            row["chosen_only"] += int(proposed[1] and not other[1])
    return groups


def shared(a, b):
    ids = a.keys() & b.keys()
    return dict(
        both_changed=len(ids),
        both_gained=sum(a[s] == b[s] == "gain" for s in ids),
        both_lost=sum(a[s] == b[s] == "loss" for s in ids),
        opposite=sum({a[s], b[s]} == {"gain", "loss"} for s in ids),
    )


def registered(plan, added):
    header = plan["registry"]
    sequence = header["order"]
    if (
        header["count"] != 114
        or header["sha256"] != EARLIER
        or len(set(sequence)) != len(sequence)
        or set(sequence) | {"registry"} != set(plan)
    ):
        raise ValueError("inconsistent pre-score registration")
    selected = {tag: {"BANDS": pin} for tag, pin in BANDS.items()}
    labels = set()
    for key in sequence:
        tag, name = key.split("-")
        info = plan[key]
        distance = info["changed"]
        if (
            tag not in selected
            or name == "BANDS"
            or name not in lineup.RUNS
            or type(distance) is not int
            or not 0 <= distance <= report.TOTAL
            or info["total"] != report.TOTAL
            or info["stem"] != info["name"]
            or info["name"] != tag + name.lower()
            or info["action"] != ("score" if distance >= 2 else "withhold" if distance else "same")
        ):
            raise ValueError("invalid frozen proposal")
        if info["action"] == "score":
            selected[tag][name] = info["sha256"]
            labels.add(tag.upper() + " · " + name)
    if labels != set(added):
        raise ValueError("unexpected or missing official comparisons")
    return selected


def load(bank, name, scores, pin):
    stem = bank.name[0] + name.lower()
    if scores != bank / f"{stem}-results.json" or lineup.check(bank, stem, stem) != pin:
        raise ValueError("submission does not match registration")
    items = changes.signatures(bank / "runs" / stem)
    data = report.read(scores)
    report.score(data)
    if items.keys() != data["samples"].keys():
        raise ValueError("different sample identifiers")
    return {sid: (row, data["samples"][sid]) for sid, row in items.items()}


def analyze(registry, digest, plan, plan_digest):
    if lineup.digest(registry) != digest or lineup.digest(plan) != plan_digest:
        raise ValueError("registry or registration changed")
    if (
        hashlib.sha256(b"".join(registry.read_bytes().splitlines(keepends=True)[:114])).hexdigest()
        != EARLIER
    ):
        raise ValueError("unexpected initial results")
    entries = report.registry(registry)
    selected = registered(report.read(plan), [name for name, _ in entries[114:]])
    paths = dict(entries)
    answer, changesets = {}, {}
    for tag, methods in selected.items():
        table = {
            name: load(Path(tag + "db"), name, paths[tag.upper() + " · " + name], pin)
            for name, pin in methods.items()
        }
        if tag == "j":
            ids = table["BANDS"].keys()
        elif table["BANDS"].keys() != ids:
            raise ValueError("different development observations")
        rows, shifts, parts = {}, {}, {}
        for method in table:
            if method == "BANDS":
                continue
            rows[method], shifts[method] = effects(table["BANDS"], table[method])
            if method in PARTS and set(PARTS[method]) <= table.keys():
                parts[method] = decomposition(table, method)
        answer[tag] = dict(methods=rows, components=parts)
        changesets[tag] = shifts
    j, n = changesets["j"], changesets["n"]
    both = {name: shared(j[name], n[name]) for name in sorted(j.keys() & n.keys())}
    return dict(registry=digest, registration=plan_digest, banks=answer, shared=both)


if __name__ == "__main__":
    import json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("registry", type=Path)
    parser.add_argument("digest")
    parser.add_argument("plan", type=Path)
    parser.add_argument("plan_digest")
    args = parser.parse_args()
    print(json.dumps(analyze(**vars(args)), sort_keys=True, indent=2))
