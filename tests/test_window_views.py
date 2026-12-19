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
                                 c.BALANCE_BASIS: "concentration", c.CELL_EXPOSURE: 24e9,
                                 c.THRESHOLD_VOLUME: 1.0,
                                 c.D_GLC: value * factor * 1e9 * c.MW_GLC / c.PG_PER_G,
                                 c.D_PRODUCT: np.nan,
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
        c._state["clones"] = ["Sample-A", "7E5", "Reference"]
        self.df["Clone"] = self.df.Clone.map({"C": "Sample-A", "A": "7E5", "B": "Reference"})
        view = c.make_window_view(0, 24, kind="heatmap")
        spec = view["plots"]["Z_heatmap"]
        self.assertEqual(spec["traces"][0]["x"], [0, 1, 2])
        self.assertEqual(spec["layout"]["xaxis"]["ticktext"], ["Sample-A", "7E5", "Reference"])
        self.assertEqual(spec["layout"]["xaxis"]["range"], [-.5, 2.5])
        self.assertEqual(spec["traces"][0]["customdata"][0][1][4], "7E5")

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
        self.assertTrue(any("No parameter can be calculated" in n for n in view["notes"]))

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

    def shared_request(self, control="B", enabled=True, alpha=.05):
        return {"settings": {"control": control, "stats_enabled": enabled, "alpha": alpha},
                "windows": {"exp": {"start": 0, "end": 24},
                            "stat": {"start": 24, "end": 48}, "heatmap": {"phase": "stat"}}}

    def test_shared_control_and_statistics_apply_to_every_view_and_clone_order(self):
        colors = dict(c._state["pal"])
        response = c.update_comparison_views_json(json.dumps(self.shared_request()))
        self.assertEqual(response["clones"], ["B", "C", "A"])
        self.assertEqual(c._state["base_pal"], colors)
        self.assertEqual(c._state["pal"]["B"], c.CONTROL_COLOR)
        self.assertEqual(c._state["pal"]["A"], colors["A"])
        for slot, view in response["window_views"].items():
            self.assertEqual(view["config"]["control"], "B")
            self.assertTrue(view["config"]["stats_enabled"])
            self.assertTrue(all(row["control"] == "B" and row["clone"] != "B" for row in view["statistics"]))
        for family in ["scatter", "lines", "correlations"]:
            specs = [spec for spec in response["plots"][family].values() if spec]
            self.assertTrue(specs)
            for spec in specs:
                self.assertEqual(spec["traces"][0]["meta"]["clone"], "B")
        self.assertEqual(response["plots"]["bars"]["09_qGlc_Exp"]["layout"]["xaxis"]["ticktext"], ["B", "C", "A"])
        self.assertEqual(response["plots"]["heatmap"]["Z_heatmap"]["layout"]["xaxis"]["ticktext"], ["B", "C", "A"])
        self.assertEqual(response["window_views"]["exp"]["config"]["start"], 0)
        self.assertEqual(response["window_views"]["stat"]["config"]["start"], 24)
        self.assertEqual(response["window_views"]["heatmap"]["config"]["start"], 24)

    def test_shared_statistics_can_be_disabled_and_control_changes_preserve_remaining_order(self):
        c.update_comparison_views_json(json.dumps(self.shared_request()))
        response = c.update_comparison_views_json(json.dumps(self.shared_request("A", enabled=False)))
        self.assertEqual(response["clones"], ["A", "C", "B"])
        for view in response["window_views"].values():
            self.assertFalse(view["config"]["stats_enabled"])
            self.assertEqual(view["config"]["control"], "A")
            self.assertEqual(view["statistics"], [])
        plots = c.regenerate_plots(json.dumps(c._state["pal"]))
        self.assertEqual(plots["bars"]["09_qGlc_Exp"]["layout"]["xaxis"]["ticktext"][0], "A")

    def test_invalid_shared_update_is_atomic(self):
        c.update_comparison_views_json(json.dumps(self.shared_request()))
        previous = {slot: dict(config) for slot, config in c._state["window_views"].items()}
        request = self.shared_request("A", enabled=False)
        request["windows"]["exp"]["end"] = 0
        with self.assertRaises(ValueError):
            c.update_comparison_views_json(json.dumps(request))
        self.assertEqual(c._state["clones"], ["B", "C", "A"])
        self.assertEqual(c._state["comparison_settings"]["control"], "B")
        self.assertEqual(c._state["window_views"], previous)

    def test_latest_response_restores_order_if_browser_discarded_a_superseded_response(self):
        c.update_comparison_views_json(json.dumps(self.shared_request()))
        request = self.shared_request()
        request["clone_order"] = ["C", "A", "B"]  # Browser still shows the original order.
        response = c.update_comparison_views_json(json.dumps(request))
        self.assertIn("scatter", response["plots"])
        self.assertEqual(response["clones"][0], "B")
        first = next(spec for spec in response["plots"]["scatter"].values() if spec)
        self.assertEqual(first["traces"][0]["meta"]["clone"], "B")

    def test_significance_marks_and_replicates_share_finite_numeric_bar_positions(self):
        c._state["clones"] = ["Sample-A", "7E5", "Reference"]
        c._state["pal"] = c._palette(c._state["clones"])
        self.df["Clone"] = self.df.Clone.map({"C": "Sample-A", "A": "7E5", "B": "Reference"})
        view = c.make_window_view(0, 24, stats_enabled=True, control="Reference")
        spec = view["plots"]["09_qGlc_Exp"]
        axis = spec["layout"]["xaxis"]
        self.assertEqual(axis["range"], [-.5, 2.5])
        self.assertEqual(axis["ticktext"], ["Reference", "Sample-A", "7E5"])
        self.assertEqual(spec["layout"]["barmode"], "overlay")
        marks = [a for a in spec["layout"]["annotations"] if a.get("xref") == "x"]
        self.assertTrue(any(a["x"] == 2 for a in marks))
        for trace in spec["traces"]:
            center = axis["ticktext"].index(trace["meta"]["clone"])
            self.assertTrue(all(abs(x - center) <= .081 for x in trace["x"]))
        self.assertTrue(all(isinstance(a["x"], int) and 0 <= a["x"] < 3 for a in marks))
        json.dumps(view, allow_nan=False)

    def test_control_is_gray_first_in_both_bar_windows_after_every_palette_change(self):
        c.update_comparison_views_json(json.dumps(self.shared_request()))
        for palette in [{"C": "#ff0000", "A": "#0000ff", "B": c.CONTROL_COLOR},
                        {"C": "#112233", "A": "#445566", "B": c.CONTROL_COLOR}]:
            plots = c.regenerate_plots(json.dumps(palette))
            for family in ("bars", "stationary"):
                for spec in plots[family].values():
                    if not spec:
                        continue
                    self.assertEqual(spec["layout"]["xaxis"]["ticktext"][0], "B")
                    bars = [t for t in spec["traces"] if t["type"] == "bar"]
                    self.assertEqual(bars[0]["meta"]["clone"], "B")
                    self.assertEqual(bars[0]["marker"]["color"], c.CONTROL_COLOR)
                    self.assertEqual(next(t for t in bars if t["name"] == "A")["marker"]["color"], palette["A"])

    def test_switching_control_restores_the_previous_color_and_preserves_tests(self):
        c.update_comparison_views_json(json.dumps(self.shared_request()))
        palette = {"C": "#112233", "A": "#445566", "B": "#778899"}
        c.regenerate_plots(json.dumps(palette))
        response = c.update_comparison_views_json(json.dumps(self.shared_request("A", enabled=False)))
        self.assertEqual(response["palette"]["A"], c.CONTROL_COLOR)
        self.assertEqual(response["palette"]["B"], palette["B"])
        self.assertEqual(response["base_palette"], palette)
        self.assertEqual(response["clones"], ["A", "C", "B"])
        self.assertTrue(all(view["statistics"] == [] for view in response["window_views"].values()))
        restored = c.update_comparison_views_json(json.dumps(self.shared_request()))
        self.assertEqual(restored["palette"]["A"], palette["A"])
        self.assertEqual(restored["palette"]["B"], c.CONTROL_COLOR)

    def test_initial_control_is_generic_and_can_be_changed_without_statistics(self):
        result = c.run_analysis(
            "t_hr,Clone,Rep,VCD,Glc_g_L\n"
            "0,A,1,1000000,5\n24,A,1,2000000,4\n"
            "0,Reference,1,1000000,5\n24,Reference,1,2000000,3\n",
            use_volume=False, fluor_channels="")
        self.assertEqual(result["info"]["clones"], ["A", "Reference"])
        self.assertEqual(result["info"]["palette"]["A"], c.CONTROL_COLOR)
        for view in result["window_views"].values():
            self.assertEqual(view["config"]["control"], "A")
            self.assertFalse(view["config"]["stats_enabled"])
            self.assertEqual(view["statistics"], [])
        bars = result["plots"]["bars"]["09_qGlc_Exp"]
        self.assertEqual(bars["layout"]["xaxis"]["ticktext"][0], "A")


if __name__ == "__main__":
    unittest.main()
