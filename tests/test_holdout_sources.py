"""Reject unpinned files or already populated synthetic trial inputs."""

import re
import subprocess
import tempfile
import unittest
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
SCRIPT = SCRIPTS / "holdout_sources.sh"


class HoldoutSourcesTests(unittest.TestCase):
    def test_wrong_manifest_cannot_populate_a_trial(self):
        with tempfile.TemporaryDirectory() as root:
            parent = Path(root)
            folder = parent / "trial"
            folder.mkdir()
            for manifest in ("additions.sha256", "j-additions.sha256"):
                (parent / manifest).write_text("a" * 64 + "  precision/other.json\n")
            status = subprocess.run(["bash", SCRIPT, parent, folder], capture_output=True)
            self.assertNotEqual(status.returncode, 0)
            self.assertEqual(list(folder.iterdir()), [])

    def test_prior_files_or_links_abort_before_copying(self):
        with tempfile.TemporaryDirectory() as root:
            parent = Path(root)
            for name in ("precision", "staging", "additions.sha256", "j-additions.sha256"):
                dest = parent / ("case-" + name)
                dest.mkdir()
                link = dest / name
                link.symlink_to("does-not-exist")
                status = subprocess.run(["bash", SCRIPT, parent, dest], capture_output=True)
                self.assertEqual(status.returncode, 2)
                self.assertTrue(link.is_symlink())
                self.assertEqual(list(dest.iterdir()), [link])

    def test_required_manifests_and_call_order(self):
        source = SCRIPT.read_text()
        required = re.findall(r"^([a-f0-9]{64})  (\S+)$", source, re.M)
        self.assertEqual([name for _, name in required], ["additions.sha256", "j-additions.sha256"])
        sequence = (SCRIPTS / "holdout_predict.sh").read_text()
        self.assertLess(sequence.index("holdout_sources.sh"), sequence.index("replay_window.sh"))
        replay = (SCRIPTS / "replay_predict.sh").read_text()
        for _, name in required:
            self.assertIn("sha256sum --quiet --check " + name, replay)
