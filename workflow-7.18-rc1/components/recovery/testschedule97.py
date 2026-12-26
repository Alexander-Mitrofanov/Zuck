"""Exercise the fixed choice and paired input checks on temporary strings."""

from pathlib import Path
import tempfile
import unittest
from schedule97 import (
    inspect,
    verified_module,
    verify_package,
    choice,
    joint,
    EXTRA,
    MODEL,
    sha,
)


def record(side, width=125, ident="a", base="C", delta=0):
    return f"@{ident}/{side}\n{base * width}\n+\n{'I' * (width + delta)}\n"


class Input(unittest.TestCase):
    def observe(self, left, right):
        with tempfile.TemporaryDirectory() as name:
            a, b = (Path(name) / k for k in ("a", "b"))
            a.write_text(left)
            b.write_text(right)
            result = inspect([a, b])
            self.assertEqual(result["inputs"], [sha(a), sha(b)])
            return result

    def test_choice(self):
        for width in range(100, 151):
            self.assertEqual(
                choice(width), "Joint recovery" if width <= 125 else "Rapid recovery"
            )
            self.assertEqual(
                choice(width, 112),
                "Joint recovery" if width <= 112 else "Rapid recovery",
            )
            self.assertEqual(joint(width, "short125"), width <= 125)
            self.assertTrue(joint(width, "joint"))
        for bad in (False, 0, 99, 151, 1.2, "125"):
            with self.assertRaises(ValueError):
                choice(bad)
        with self.assertRaises(ValueError):
            joint(125, "invalid")

    def test_uniform(self):
        for n in (100, 110, 112, 113, 125, 126, 135, 150):
            x = self.observe(
                record(1, n) + record(1, n, "b"), record(2, n) + record(2, n, "b")
            )
            self.assertEqual((x["width"], x["pairs"]), (n, 2))

    def test_mismatch(self):
        for a, b in [
            (record(1), record(2, 126)),
            (record(1), record(2, ident="z")),
            (record(1), ""),
            ("", ""),
            (record(2), record(1)),
            (record(1) + record(1, 135), record(2) + record(2, 135)),
        ]:
            with self.assertRaises(ValueError):
                self.observe(a, b)

    def test_alphabet(self):
        for x in [
            record(2, 99),
            record(2, 151),
            record(2, base="N"),
            record(2, base="Y"),
            record(2, delta=-1),
            record(2).replace("+", "-"),
        ]:
            with self.assertRaises(ValueError):
                self.observe(record(1), x)

    def test_digest(self):
        with tempfile.TemporaryDirectory() as name:
            root = Path(name)
            f = root / "SHA256SUMS"
            f.write_text("0" * 64 + "  wrong\n")
            with self.assertRaisesRegex(ValueError, "Wrong package"):
                verify_package(root, EXTRA)
            with self.assertRaisesRegex(ValueError, "Digest mismatch"):
                verified_module().verified(f, MODEL)

    def test_rules(self):
        m = verified_module()
        self.assertEqual(m.RAPID, choice(126))
        self.assertEqual(m.JOINT, choice(125))
        self.assertFalse(m.allow([11, 11]))
        self.assertTrue(m.allow([5, 12]))
        self.assertFalse(m.allow([4, 12]))
