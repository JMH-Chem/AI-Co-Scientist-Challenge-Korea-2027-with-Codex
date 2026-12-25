import unittest

from pxrd.refit.fallback import audit


class FallbackTest(unittest.TestCase):
    def setUp(self):
        self.public = {"a": (b"x", b"y"), "b": (b"z",)}
        self.revised = {"a": (b"x", b"q"), "b": (b"w",)}
        self.window = dict(self.public, a=(b"c", b"new"))
        self.hybrid = dict(self.revised, a=self.window["a"])

    def test_keep_entire_generated_mixture(self):
        result = audit(self.public, self.revised, self.window, self.hybrid, {"a"})
        self.assertEqual(result["public"]["changed"], 2)
        self.assertEqual(result["window"]["changed"], 1)
        self.assertEqual(result["masked"], 1)
        self.assertEqual(result["window"]["count_changed"], 0)

    def test_generated_phase_or_public_companion_changed(self):
        for row in ((b"z", b"new"), (b"c", b"substitute")):
            with self.assertRaisesRegex(ValueError, "co-phases"):
                audit(self.public, self.revised, self.window, dict(self.hybrid, a=row), {"a"})

    def test_wrong_public_fallback_or_count(self):
        with self.assertRaisesRegex(ValueError, "fallback"):
            audit(self.public, self.revised, self.window, self.window, {"a"})
        extra = dict(self.revised, b=(b"w", b"v"))
        with self.assertRaisesRegex(ValueError, "count"):
            audit(self.public, extra, self.window, self.hybrid, {"a"})
        with self.assertRaisesRegex(ValueError, "unknown"):
            audit(self.public, self.revised, self.window, self.hybrid, {"a", "c"})
