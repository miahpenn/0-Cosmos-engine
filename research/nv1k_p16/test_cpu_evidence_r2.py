"""New offline synthetic controls only; no previous suite or fixture execution."""
import tempfile
import unittest
from pathlib import Path
from cpu_evidence_r2 import classify, collect

GOOD = "processor : 0\nflags : fpu avx2 avx512f avx512cd\n"
MISS = "processor : 1\nflags : fpu avx2\n"

class TestCPU(unittest.TestCase):
    def test_all_match(self):
        self.assertEqual(classify(GOOD), "hardware_miss=false")
    def test_explicit_miss(self):
        self.assertEqual(classify(GOOD + "\n" + MISS), "hardware_miss=true")
    def test_missing_file(self):
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(FileNotFoundError):
                collect(Path(d) / "absent")
    def test_empty(self):
        for text in ("", " \n"):
            with self.subTest(text=text), self.assertRaises(ValueError):
                classify(text)
    def test_malformed_and_missing_fields(self):
        for text in ("processor : 0", "flags : avx2", "processor : 0\nflags :",
                     "processor : 0\nflags : @bad", "processor : nope\nflags : avx2",
                     GOOD + "bad line\n"):
            with self.subTest(text=text), self.assertRaises(ValueError):
                classify(text)
    def test_duplicate_records(self):
        for text in (GOOD + "\n" + GOOD, GOOD + "flags : avx2\n",
                     GOOD + "processor : 1\n"):
            with self.subTest(text=text), self.assertRaises(ValueError):
                classify(text)
    def test_miss_then_malformed_is_failure(self):
        with self.assertRaises(ValueError):
            classify(MISS + "\nprocessor : 2\n")
    def test_missing_output_not_a_miss(self):
        # Contract for caller: only exact string + success permits continuation.
        def eligible(rc, output):
            return rc == 0 and output == "hardware_miss=true"
        for rc, output in ((2, ""), (0, ""), (2, "hardware_miss=true"),
                           (0, "hardware_miss=true\nhardware_miss=false")):
            self.assertFalse(eligible(rc, output))
        self.assertTrue(eligible(0, "hardware_miss=true"))

if __name__ == "__main__":
    unittest.main()
