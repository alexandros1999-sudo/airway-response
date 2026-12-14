import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from analysis import audit, effects, load_data, pair_samples


class TestResponse(unittest.TestCase):
    def setUp(self):
        self.meta = pd.DataFrame({"celltype": list("AABBCCDD"),
                                  "dex": ["control", "treated"] * 4},
                                 index=pd.Index(list("abcdefgh"), name="id"))
        # Five unchanged genes keep the median size factor at one.
        self.x = pd.DataFrame([[20] * 8] * 5 + [[15, 63] * 4, [15, 255] + [15, 16] * 3,
                                               [15, 63] * 3 + [15, 10], [0] * 8],
                              columns=self.meta.index)

    def test_known_log_ratio(self):
        table, _, _ = audit(self.x, self.meta)
        self.assertAlmostEqual(table.loc[5, "mean_log2_change"], 2)
        self.assertTrue(table.loc[5, "stable"])
        self.assertNotIn(8, table.index)

    def test_influential_line(self):
        table, _, _ = audit(self.x, self.meta)
        self.assertTrue(table.loc[6, "selected"])
        self.assertEqual(table.loc[6, "omission_passes"], 3)
        self.assertFalse(table.loc[6, "stable"])

    def test_direction_reversal(self):
        table, _, _ = audit(self.x, self.meta)
        self.assertGreater(table.loc[7, "mean_log2_change"], 1)
        self.assertFalse(table.loc[7, "selected"])

    def test_pair_by_id(self):
        expected = audit(self.x, self.meta)[0]
        actual = audit(self.x.iloc[:, ::-1], self.meta.sample(frac=1, random_state=2))[0]
        pd.testing.assert_frame_equal(expected, actual)

    def test_missing_pair(self):
        with self.assertRaises(ValueError):
            pair_samples(self.x.drop(columns="a"), self.meta.drop("a"))

    def test_duplicate_condition(self):
        self.meta.loc["a", "dex"] = "treated"
        with self.assertRaises(ValueError):
            pair_samples(self.x, self.meta)

    def test_invalid_counts(self):
        for bad in [-1, np.inf, np.nan]:
            x = self.x.astype(float)
            x.iloc[0, 0] = bad
            with self.assertRaises(ValueError):
                pair_samples(x, self.meta)

    def test_depth_correction(self):
        x = self.x.iloc[:5].copy()
        x["a"] *= 3
        change, factors = effects(x, pair_samples(x, self.meta))
        self.assertAlmostEqual(factors.a / factors.b, 3)
        np.testing.assert_allclose(change, 0, atol=1e-10)

    def test_tampered_input(self):
        with TemporaryDirectory() as tmp:
            (Path(tmp) / "airway_scaledcounts.csv").write_text("changed")
            with self.assertRaisesRegex(ValueError, "Checksum"):
                load_data(Path(tmp))


if __name__ == "__main__":
    unittest.main()
