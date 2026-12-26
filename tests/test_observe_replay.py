"""File-open audit on a small artificial replay, with negative controls."""

import importlib.util
import unittest
from pathlib import Path

SOURCE = Path(__file__).resolve().parents[1] / "scripts" / "observe_replay.py"
SPEC = importlib.util.spec_from_file_location("observe_replay", SOURCE)
observe = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(observe)


def line(target, requested="pxrd/library.py"):
    return f'235 openat(AT_FDCWD</work>, "{requested}", O_RDONLY) = 4<{target}>\n'.encode()


class OpenReview(unittest.TestCase):
    def setUp(self):
        self.root = Path("/work")
        self.config = observe.groups(
            "retry",
            *(
                Path(p)
                for p in (
                    "/work/src",
                    "/work",
                    "/work/in",
                    "/dev/shm/new",
                    "/work/native",
                    "/work/env",
                    "/opt/runtime",
                )
            ),
        )
        self.events = [
            line("/work/" + observe.ARCHIVES[0]),
            line("/work/src/pxrd/library.py"),
            line("/work/env/bin/python"),
            line("/work/in/" + "samples.json"),
            line("/work/in/profiles.npz"),
            line("/work/native/pxrd_cpu.so"),
            line("/dev/shm/new/bank/expanded.db"),
            b'236 openat2(AT_FDCWD, "lib.so", {flags=O_RDONLY}, 24) = 8</usr/lib/lib.so>\n',
            b'237 open("/dev/fd/50", O_RDONLY) = 12<pipe:[11]>\n',
            b'237 creat("out", 0600) = 3</dev/shm/new/out>\n',
        ]

    def report(self, new=()):
        return observe.summarize([*self.events, *new], self.config, self.root)

    def test_minimal_archives_per_method(self):
        roots = [
            Path(p)
            for p in (
                "/work/src",
                "/work",
                "/work/in",
                "/dev/shm/new",
                "/work/native",
                "/work/env",
                "/opt/runtime",
            )
        ]
        self.config = observe.groups("bands", *roots)
        self.events.extend(line("/work/" + name) for name in observe.ARCHIVES[1:])
        self.assertTrue(self.report()["accepted"])
        mono = line("/work/" + observe.MONO)
        self.assertFalse(self.report([mono])["accepted"])
        self.config = observe.groups("tilt", *roots)
        self.assertIn(observe.MONO, self.report()["missing"])
        self.assertTrue(self.report([mono])["accepted"])
        self.assertFalse(self.report([mono, line("/work/src/docs/tilt.md")])["accepted"])
        parents = line("/work/src/docs/ensemble-inputs.sha256")
        self.assertFalse(self.report([mono, parents])["accepted"])
        self.config = observe.groups("ensemble", *roots)
        self.assertTrue(self.report([mono, parents])["accepted"])
        n_only = line("/work/src/docs/ensemble-replay-n.sha256")
        self.assertFalse(self.report([mono, parents, n_only])["accepted"])
        joined = line("/work/src/docs/branches-inputs.sha256")
        self.assertFalse(self.report([mono, parents, joined])["accepted"])
        self.config = observe.groups("branches", *roots)
        self.assertTrue(self.report([mono, parents, joined])["accepted"])
        self.assertFalse(self.report([mono, parents, joined, n_only])["accepted"])
        final = line("/work/src/docs/routed-inputs.sha256")
        self.assertFalse(self.report([mono, parents, joined, final])["accepted"])
        self.config = observe.groups("routed", *roots)
        resource = line("/work/pxrd-symprec-templates.tar.zst")
        self.assertFalse(self.report([mono, parents, joined, final])["accepted"])
        self.assertTrue(self.report([mono, parents, joined, final, resource])["accepted"])
        self.assertFalse(self.report([mono, parents, joined, final, resource, n_only])["accepted"])
        self.config = observe.groups("symprec", *roots)
        resource = line("/work/pxrd-symprec-templates.tar.zst")
        self.assertFalse(self.report([])["accepted"])
        self.assertTrue(self.report([resource])["accepted"])
        self.config = observe.groups("contact", *roots)
        resource = line("/work/pxrd-contact-templates.tar.zst")
        self.assertFalse(self.report([])["accepted"])
        self.assertTrue(self.report([resource])["accepted"])
        self.config = observe.groups("excess", *roots)
        self.assertTrue(self.report([mono])["accepted"])
        self.config = observe.groups("inclined", *roots)
        resource = line("/work/pxrd-inclined-templates.tar.zst")
        self.assertFalse(self.report([mono])["accepted"])
        self.assertFalse(self.report([resource])["accepted"])
        self.assertTrue(self.report([mono, resource])["accepted"])
        with self.assertRaisesRegex(ValueError, "unknown"):
            observe.groups("last", *roots)

    def test_successful_opens_only(self):
        result = self.report()
        self.assertTrue(result["accepted"])
        self.assertEqual(result["successful_opens"], 10)
        self.assertEqual(result["processes_with_open"], 3)
        self.assertEqual(result["expanded_db"], 1)
        self.assertEqual(result["native_modules"], 1)
        self.assertEqual(result["operations"]["openat"], 7)
        self.assertEqual(result["categories"]["replay"], 2)
        self.assertEqual(result["categories"]["pipe"], 1)

    def test_path_after_resolution_and_hidden_files(self):
        for target in (
            "/work/in/reference/file.cif",
            "/work/env/target.json",
            "/dev/shm/new/bank/jbands-results.json",
            "/work/src/pxrd/test.json",
        ):
            result = self.report([line(target)])
            self.assertFalse(result["accepted"])
            self.assertEqual(result["categories"]["forbidden"], 1)
        for target in (
            "/work/src/docs/development.md",
            "/work/staging/expanded.db",
            "/work/in/other.json",
            "/work/src-old/pxrd/library.py",
            "/work/" + observe.ARCHIVES[1],
            "/dev/shm/other/db",
        ):
            result = self.report([line(target)])
            self.assertFalse(result["accepted"])
            self.assertEqual(result["categories"]["undeclared"], 1)

    def test_incomplete_and_malformed(self):
        for record in (
            b"unrecognized",
            b"24 openat(unfinished ...\n",
            line("samples.json"),
            line("/work/src/pxrd/../../target"),
            line("/work/env/truncated..."),
            line("/work/src/pxrd/\\123"),
            line("/work/src/pxrd/ambiguous>"),
        ):
            result = self.report([record])
            self.assertFalse(result["accepted"])
            self.assertEqual(result["unparsed"], 1)
        self.events.pop(6)
        self.assertFalse(self.report()["accepted"])
        self.events.pop(3)
        self.assertIn("samples.json", self.report()["missing"])

    def test_native_import_directory_alone_is_not_a_loaded_library(self):
        self.events[5] = line("/work/native")
        self.assertFalse(self.report()["accepted"])
