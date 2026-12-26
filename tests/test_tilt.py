"""Use only monoclinic motifs for a public-only trial and keep FB changes."""

import json
import tempfile
import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from pxrd.prototypes import ablation, joint, mono, replace


class TiltTest(unittest.TestCase):
    def test_separate_public_library_and_guard(self):
        frozen = {
            "same": dict(original=[1], dev=13000, model=None),
            "fb": dict(original=[2], dev=14000, model=None),
        }
        fallback = {
            "same": dict(original=[1], balanced=[1]),
            "fb": dict(original=[2], balanced=[3]),
        }
        logs = dict.fromkeys(frozen, {"case": "synthetic"})
        data = list(frozen), [{"O"}, {"Cu"}], [1.0, 2.0]
        names = ("ids", "elements", "data", "logs", "frozen", "family", "solver", "preserve")
        with (
            tempfile.TemporaryDirectory() as folder,
            patch.multiple(joint, **dict.fromkeys(names), create=True),
            patch.object(joint.run, "db", None, create=True),
            patch.object(joint.run, "read", return_value=data),
            patch.object(joint, "read", side_effect=[logs, frozen, fallback]),
            patch.object(mono, "initialize") as init,
            patch.object(replace, "libraries") as other,
            patch.object(joint, "Pool") as pool,
            patch.object(ablation, "ablation", return_value=(frozen["same"], {})) as solve,
            redirect_stdout(StringIO()),
        ):
            pool.return_value.__enter__.return_value.imap.side_effect = map
            args = SimpleNamespace(
                inputs="input",
                fits="fits",
                window="bands",
                public="fb",
                library="mono",
                tilt=True,
                supported=None,
                excess=None,
                witness=None,
                replace=None,
                workers=1,
                output=Path(folder) / "output.jsonl",
            )
            joint.main(args)
            init.assert_called_once_with("mono")
            other.assert_not_called()
            solve.assert_called_once_with(
                1.0, None, logs["same"], {"O"}, frozen["same"], generator=(mono,), wide=True
            )
            output = dict(map(json.loads, args.output.read_text().splitlines()))
            self.assertEqual(output, frozen)

    def test_generated_prediction_is_never_reopened(self):
        log = {"levels": [{"rows": [1], "dev": 22000}]}
        model = dict(dev=9300, parents=[], elements=["Cu"])
        prior = dict(original=[1], model=model, dev=22000)
        with patch.object(ablation, "weakest") as assess:
            result, counts = ablation.ablation(
                None, None, log, {"Cu"}, prior, generator=(mono,), wide=True
            )
        assess.assert_not_called()
        self.assertIs(result, prior)
        self.assertEqual(counts["preserved"], 1)
