import io
import json
import math
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd
from scipy import stats

import clonalyzer as c


class WindowViewTests(unittest.TestCase):
    def setUp(self):
        rows = []
        for clone, values in {"C": [1., 2., 3.], "A": [10., 12., 14.], "B": [1.1, 2.1, 3.1]}.items():
            for rep, value in enumerate(values, 1):
                for start, end, factor in [(0, 24, 1), (24, 48, 2)]:
                    rows.append({"Clone": clone, "Rep": str(rep), "t_hr": end,
                                 c.INTERVAL_START: start, c.INTERVAL_DT: end - start,
                                 c.FEED_COL: False, c.PHASE: c.PHASE_EXP,
                                 c.MU: value * factor / 100, c.QGLC_PMOL: value * factor,
                                 c.QP: np.nan})
        self.df = pd.DataFrame(rows)
        c._state.clear()
        c._state.update(df=self.df, clones=["C", "A", "B"], pal=c._palette(["C", "A", "B"]),
                        fluor_set=None, summary=pd.DataFrame(), show_postfeed=False)

    def test_windows_recalculate_independently_of_original_phase_labels(self):
        exp = c.make_window_view(0, 24)
        stationary = c.make_window_view(24, 48, phase="stat")
        a = pd.read_csv(io.StringIO(exp["summary_csv"]))
        b = pd.read_csv(io.StringIO(stationary["summary_csv"]))
        np.testing.assert_allclose(b[c.QGLC_PMOL], a[c.QGLC_PMOL] * 2)
        self.assertIn("09_qGlc_Stat", stationary["plots"])
        self.assertNotIn("09_qGlc_Exp", stationary["plots"])
        self.assertEqual(b[f"{c.QGLC_PMOL}_coverage_h"].tolist(), [24] * 9)

    def test_no_pseudoreplication_and_known_welch_result(self):
        view = c.make_window_view(0, 48, stats_enabled=True, control="C")
        row = next(r for r in view["statistics"] if r["parameter"] == c.QGLC_PMOL and r["clone"] == "A")
        self.assertEqual(row["n_clone"], 3)  # not 6 timepoints
        self.assertEqual(row["n_control"], 3)
        # For A=[10,12,14] and C=[1,2,3], t=10/sqrt(5/3), df=50/17.
        expected_t = 10 / math.sqrt(5 / 3)
        expected_p = 2 * stats.t.sf(expected_t, 50 / 17)
        self.assertAlmostEqual(row["t_statistic"], expected_t)
        self.assertAlmostEqual(row["p_value"], expected_p)
        self.assertGreaterEqual(row["p_adjusted"], row["p_value"])
        self.assertTrue(row["significant"])
        self.assertFalse(any(r["clone"] == "C" for r in view["statistics"]))

    def test_holm_step_down_known_values_and_untestable_family_members(self):
        np.testing.assert_allclose(c._holm_adjust([.01, .04, .03]), [.03, .06, .06])
        self.assertEqual(c._holm_adjust([.01, None]), [.02, None])
        self.assertEqual(c._holm_adjust([]), [])

    def test_statistics_are_optional_and_disabled_by_default(self):
        with patch.object(c.stats, "ttest_ind", side_effect=AssertionError("Stats must be off")):
            for kind in ["bars", "heatmap"]:
                view = c.make_window_view(0, 48, kind=kind)
                self.assertEqual(view["statistics"], [])
                self.assertFalse(view["config"]["stats_enabled"])
                if kind == "heatmap":
                    self.assertEqual(view["plots"]["Z_heatmap"]["layout"]["annotations"], [])

    def test_heatmap_z_scores_are_standardized_across_clone_means(self):
        view = c.make_window_view(0, 24, kind="heatmap")
        z = np.array(view["plots"]["Z_heatmap"]["traces"][0]["z"])
        expected = np.array([2, 12, 2.1])
        expected = (expected - expected.mean()) / expected.std(ddof=0)
        np.testing.assert_allclose(z[0], expected)
        np.testing.assert_allclose(z.mean(axis=1), 0, atol=1e-14)
        np.testing.assert_allclose(z.std(axis=1), 1)
        json.dumps(view, allow_nan=False)

    def test_heatmap_dots_match_adjusted_tests_and_use_global_family(self):
        view = c.make_window_view(0, 24, kind="heatmap", stats_enabled=True, control="C")
        annotations = view["plots"]["Z_heatmap"]["layout"]["annotations"]
        significant = [r for r in view["statistics"] if r["significant"]]
        self.assertEqual(len(annotations), len(significant))
        self.assertTrue(all(a["text"] == "●" and a["x"] != 0 for a in annotations))
        self.assertTrue(all(r["family_size"] == 4 for r in view["statistics"]))
        bars = c.make_window_view(0, 24, stats_enabled=True, control="C")
        self.assertTrue(all(r["family_size"] == 2 for r in bars["statistics"]))

    def test_heatmap_has_explicit_cell_coordinates_for_clone_ids_like_scientific_notation(self):
        c._state["clones"] = ["2F2", "3E8", "WT"]
        self.df["Clone"] = self.df.Clone.map({"C": "2F2", "A": "3E8", "B": "WT"})
        view = c.make_window_view(0, 24, kind="heatmap")
        spec = view["plots"]["Z_heatmap"]
        self.assertEqual(spec["traces"][0]["x"], [0, 1, 2])
        self.assertEqual(spec["layout"]["xaxis"]["ticktext"], ["2F2", "3E8", "WT"])
        self.assertEqual(spec["layout"]["xaxis"]["range"], [-.5, 2.5])
        self.assertEqual(spec["traces"][0]["customdata"][0][1][4], "3E8")

    def test_missing_data_zero_variance_and_single_clone_are_not_significant(self):
        self.df.loc[self.df.Clone == "C", c.MU] = 1
        self.df.loc[self.df.Clone == "A", c.MU] = 2
        self.df.loc[(self.df.Clone == "A") & (self.df.Rep != "1"), c.QGLC_PMOL] = np.nan
        view = c.make_window_view(0, 24, stats_enabled=True, control="C")
        a_rows = [r for r in view["statistics"] if r["clone"] == "A"]
        self.assertEqual({r["status"] for r in a_rows}, {"zero_variance", "insufficient_replicates"})
        self.assertTrue(all(r["p_adjusted"] is None and not r["significant"] for r in a_rows))
        self.df[c.MU] = 1
        self.df.loc[self.df.Clone != "C", c.QGLC_PMOL] = np.nan
        view = c.make_window_view(0, 24, kind="heatmap")
        z = view["plots"]["Z_heatmap"]["traces"][0]["z"]
        self.assertEqual(z[0], [0, 0, 0])
        self.assertEqual(z[1], [None, None, None])

    def test_invalid_control_window_and_no_intervals(self):
        for start, end in [(24, 24), (-1, 24), (np.nan, 48)]:
            with self.assertRaises(ValueError):
                c.make_window_view(start, end)
        with self.assertRaises(ValueError):
            c.make_window_view(0, 48, stats_enabled=True, control="missing")
        view = c.make_window_view(1, 23, kind="heatmap")
        self.assertEqual(view["plots"], {})
        self.assertTrue(any("No hay parámetros" in n for n in view["notes"]))

    def test_palette_regeneration_keeps_selected_window_control_and_statistics(self):
        c.make_window_view(24, 48, stats_enabled=True, control="C")
        c.make_window_view(0, 24, phase="stat")
        c.make_window_view(24, 48, kind="heatmap", stats_enabled=True, control="B")
        plots = c.regenerate_plots('{"A":"#123456"}')
        bar = plots["bars"]["09_qGlc_Exp"]
        self.assertEqual(bar["layout"]["meta"]["window"]["start"], 24)
        self.assertEqual(bar["layout"]["meta"]["window"]["control"], "C")
        self.assertTrue(bar["layout"]["meta"]["window"]["stats_enabled"])
        trace = next(t for t in bar["traces"] if t["type"] == "bar" and t["name"] == "A")
        self.assertEqual(trace["marker"]["color"], "#123456")
        self.assertEqual(plots["heatmap"]["Z_heatmap"]["layout"]["meta"]["window"]["control"], "B")


if __name__ == "__main__":
    unittest.main()
