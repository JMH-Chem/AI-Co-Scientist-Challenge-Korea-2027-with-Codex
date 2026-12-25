"""Verify a public-only correction and a WINDOW export after freezing both.

No reference, score or alternative labels are accepted. The actual unordered
CIF bytes, including every co-phase of an indexed structure, must agree.
"""

import argparse
import json
from pathlib import Path

from pxrd.refit.changes import compare, signatures


def audit(public, revised, window, hybrid, indexed):
    if not public or not public.keys() == revised.keys() == window.keys() == hybrid.keys():
        raise ValueError("unmatched exports")
    if not indexed <= public.keys():
        raise ValueError("unknown generated sample")
    for key, phases in public.items():
        if not 1 <= len(phases) <= 4 or len(phases) != len(revised[key]):
            raise ValueError("public phase count changed")
        if key in indexed:
            if window[key] != hybrid[key]:
                raise ValueError("changed a generated structure or its public co-phases")
        elif window[key] != phases or hybrid[key] != revised[key]:
            raise ValueError("fallback did not use the corresponding public prediction")
    return dict(
        generated=len(indexed),
        public=compare(public, revised),
        window=compare(window, hybrid),
        masked=sum(public[key] != revised[key] for key in indexed),
    )


def marked(folder):
    entries = json.loads((folder / "predictions.json").read_text())
    return {
        sid for sid, names in entries.items() if any(n.startswith("cifs/indexed_") for n in names)
    }


def verify(public, revised, window, hybrid):
    data = [signatures(d) for d in (public, revised, window, hybrid)]
    indexed = marked(window)
    if marked(public) or marked(revised) or indexed != marked(hybrid):
        raise ValueError("changed indexed population")
    return audit(*data, indexed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folders", type=Path, nargs=4)
    args = parser.parse_args()
    print(json.dumps(verify(*args.folders), sort_keys=True))
