"""Synthetic checks for benchmark reporting, independent of either package."""
import math
import unittest
from unittest.mock import patch

from bench_cobra import best, checked_rows, compare


class ReportingTests(unittest.TestCase):
    def test_timing_keeps_matching_output(self):
        with patch("time.perf_counter", side_effect=[0, 1, 2, 5]):
            self.assertEqual(best(iter(["fast", "slow"]).__next__, 2), (1, "fast"))

    def test_table_integrity(self):
        baseline = {"a": [0.0], "b": [2.0]}
        compare(baseline, {"b": [2.000001], "a": [0]})
        for bad in ({}, {"a": [0]}, {"c": [0], "b": [2]}, {"a": [0], "b": [2, 3]}):
            self.assertRaises(ValueError, compare, bad, baseline)
            self.assertRaises(ValueError, compare, baseline, bad)
        self.assertRaises(ValueError, checked_rows, [("a", 1), ("a", 1)])
        self.assertRaises(ValueError, compare, {}, {})

    def test_invalid_values(self):
        for bad in (None, math.nan, math.inf, -math.inf, 1.0):
            self.assertRaises(ValueError, compare, {"a": [bad]}, {"a": [0.0]})
        self.assertRaises(ValueError, compare, {"a": [math.inf]}, {"a": [-math.inf]})


if __name__ == "__main__":
    unittest.main()
