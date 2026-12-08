"""Offline regression for catalog IDs and the timing used to stack TESS pixels."""

from pathlib import Path
from types import SimpleNamespace
import sys
import unittest

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "sweep"))
from check_candidate import R, binary_timing


class BinaryTimingTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.catalog = pd.read_csv(
            R / "eb-neighbors.csv", dtype={"source_id": str, "target_id": str}
        )
        cls.target = SimpleNamespace(source_id="2045757832953814912")

    def test_reference_eclipse(self):
        period, epoch, windows = binary_timing(
            self.target, "2045757832953825408", self.catalog
        )
        self.assertAlmostEqual(period, 0.402923682833, places=9)
        self.assertAlmostEqual(epoch, 965.30974257, places=7)
        self.assertTrue(0 < windows[0] < windows[1] < windows[2] < period / 2)

    def test_binary_belongs_to_the_field(self):
        with self.assertRaisesRegex(ValueError, "absent from this field"):
            binary_timing(self.target, "2084365293959963008", self.catalog)
