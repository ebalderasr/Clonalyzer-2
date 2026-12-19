import io
import json
import unittest

import numpy as np
import pandas as pd
from scipy import stats

import clonalyzer as c


class MethodOptionsTests(unittest.TestCase):
    def setUp(self):
        rows = []
        for clone_index, clone in enumerate(["Reference", "B", "C"]):
            for rep in range(1, 4):
                for time, cells in zip([0, 24, 48, 72], [1e6, 2e6, 8e6, 10e6]):
                    rows.append({"Clone": clone, "Rep": str(rep), "t_hr": time,
                                 "VCD": cells * (1 + time / 240 * (rep + clone_index)),
                                 "is_post_feed": False, "Glc_g_L": 8 - time / 24 * (.5 + rep / 10 + clone_index / 5),
                                 "Lac_g_L": 1 + time / 24 * (.2 + rep / 20)})
        self.result = c.run_analysis(pd.DataFrame(rows).to_csv(index=False), use_volume=False, fluor_channels="")

    def request(self, **settings):
        return {"settings": {"control": "Reference", "stats_enabled": True, "alpha": .05, **settings},
                "windows": {"exp": {"start": 0, "end": 24, "growth_method": "log_linear", "growth_start": 0, "growth_end": 48},
                            "stat": {"start": 48, "end": 72, "growth_method": "log_linear", "growth_start": 24, "growth_end": 72},
                            "heatmap": {"mode": "relative", "phase": "exp"}}}

    def test_default_analysis_is_complete_without_optional_settings(self):
        self.assertEqual(self.result["window_views"]["exp"]["config"]["growth_method"], "duration_weighted")
        self.assertEqual(self.result["window_views"]["exp"]["config"]["test_method"], "welch_holm")
        self.assertFalse(self.result["window_views"]["exp"]["config"]["stats_enabled"])
        self.assertEqual(self.result["window_views"]["heatmap"]["config"]["mode"], "relative")

    def test_regression_has_its_own_window_and_never_changes_interval_kinetics(self):
        original = c._state["df"].copy(deep=True)
        response = c.update_comparison_views_json(json.dumps(self.request(test_method="anova_tukey")))
        summary = pd.read_csv(io.StringIO(response["window_views"]["exp"]["summary_csv"]), dtype={"Rep": str})
        for row in summary.itertuples():
            observed = original[(original.Clone == row.Clone) & (original.Rep == row.Rep) & original.t_hr.between(0, 48)]
            expected = np.polyfit(observed.t_hr, np.log(observed.VCD), 1)[0]
            self.assertAlmostEqual(getattr(row, c.MU), expected)
        self.assertTrue((summary[f"{c.MU}_n_points"] == 3).all())
        self.assertTrue((summary[f"{c.MU}_estimator"] == "log_linear_regression").all())
        pd.testing.assert_frame_equal(original, c._state["df"])
        c.regenerate_plots(json.dumps(c._state["pal"]))
        self.assertEqual(c._state["window_views"]["exp"]["growth_end"], 48)
        self.assertEqual(c._state["window_views"]["exp"]["test_method"], "anova_tukey")

    def test_two_points_do_not_report_a_perfect_r_squared(self):
        view = c.make_window_view(0, 24, control="Reference", growth_method="log_linear", growth_start=0, growth_end=24)
        values = pd.read_csv(io.StringIO(view["summary_csv"]))
        self.assertTrue(values[f"{c.MU}_r2"].isna().all())
        self.assertTrue((values[f"{c.MU}_n_points"] == 2).all())

    def test_post_feed_samples_are_excluded_from_growth_regression(self):
        df = c._state["df"]
        injected = df[(df.Clone == "Reference") & (df.Rep == "1") & (df.t_hr == 24)].copy()
        injected[c.FEED_COL] = True
        injected.VCD = 1e12
        c._state["df"] = pd.concat([df, injected], ignore_index=True)
        view = c.make_window_view(0, 24, control="Reference", growth_method="log_linear", growth_start=0, growth_end=48)
        row = pd.read_csv(io.StringIO(view["summary_csv"])).query('Clone == "Reference" and Rep == 1').iloc[0]
        observed = df[(df.Clone == "Reference") & (df.Rep == "1") & df.t_hr.between(0, 48)]
        self.assertAlmostEqual(row[c.MU], np.polyfit(observed.t_hr, np.log(observed.VCD), 1)[0])

    def test_tukey_uses_all_groups_and_matches_scipy(self):
        response = c.update_comparison_views_json(json.dumps(self.request(test_method="anova_tukey")))
        view = response["window_views"]["exp"]
        summary = pd.read_csv(io.StringIO(view["summary_csv"]))
        clones = response["clones"]
        groups = [summary.loc[summary.Clone == clone, c.QGLC_PMOL].to_numpy() for clone in clones]
        expected = stats.tukey_hsd(*groups)
        for row in view["statistics"]:
            if row["parameter"] == c.QGLC_PMOL:
                self.assertAlmostEqual(row["p_adjusted"], expected.pvalue[clones.index(row["clone"]), 0])
                self.assertEqual(row["family_size"], 3)
                self.assertEqual(row["correction"], "Tukey HSD")

    def test_control_color_can_be_edited_and_survives_recalculations(self):
        c.update_comparison_views_json(json.dumps(self.request()))
        c.regenerate_plots(json.dumps({"Reference": "#123456", "B": "#abcdef", "C": "#987654"}))
        response = c.update_comparison_views_json(json.dumps(self.request()))
        self.assertEqual(response["palette"]["Reference"], "#123456")
        bars = response["plots"]["bars"]["09_qGlc_Exp"]["traces"]
        self.assertEqual(next(t for t in bars if t["type"] == "bar")["marker"]["color"], "#123456")
        request = self.request(control="B")
        response = c.update_comparison_views_json(json.dumps(request))
        self.assertEqual(response["palette"]["B"], c.CONTROL_COLOR)
        self.assertEqual(response["clones"][0], "B")

    def test_invalid_growth_window_or_method_leaves_all_views_unchanged(self):
        c.update_comparison_views_json(json.dumps(self.request()))
        previous = dict(c._state["window_views"])
        for changes in ({"growth_start": 48, "growth_end": 0}, {"growth_method": "unknown"}, {"growth_end": float("inf")}):
            request = self.request()
            request["windows"]["exp"].update(changes)
            with self.assertRaises(ValueError):
                c.update_comparison_views_json(json.dumps(request))
            self.assertEqual(c._state["window_views"], previous)

    def test_relative_map_excludes_control_and_retains_actual_percentages(self):
        response = c.update_comparison_views_json(json.dumps(self.request()))
        heat = response["window_views"]["heatmap"]
        values = pd.read_csv(io.StringIO(heat["heatmap_csv"]))
        self.assertNotIn("Reference", values.clone.unique())
        self.assertEqual(set(values.phase), {"exp", "stat"})
        for row in values.dropna(subset=["change_pct"]).itertuples():
            self.assertAlmostEqual(row.change_pct, 100 * (row.mean - row.control_mean) / abs(row.control_mean))
        for trace in heat["plots"]["Change_vs_control"]["traces"]:
            self.assertEqual((trace["zmin"], trace["zmax"]), (-100, 100))
        json.dumps(heat, allow_nan=False)

    def test_relative_map_handles_negative_zero_and_unstable_controls(self):
        response = c.update_comparison_views_json(json.dumps(self.request(stats_enabled=False)))
        exp, stationary = response["window_views"]["exp"], response["window_views"]["stat"]
        table = pd.read_csv(io.StringIO(exp["summary_csv"]))
        table.loc[table.Clone == "Reference", c.MU] = 0
        table.loc[table.Clone == "Reference", c.QGLC_PMOL] = -2
        table.loc[table.Clone == "B", c.QGLC_PMOL] = -4
        table.loc[table.Clone == "C", c.QGLC_PMOL] = 2
        table.loc[table.Clone == "Reference", c.QLAC_PMOL] = [1, 2, 3]
        exp["summary_csv"] = table.to_csv(index=False)
        heatmap = c.make_relative_heatmap(exp, stationary)
        values = pd.read_csv(io.StringIO(heatmap["heatmap_csv"]))
        glucose = values[(values.phase == "exp") & (values.parameter == c.QGLC_PMOL)].set_index("clone")
        self.assertAlmostEqual(glucose.loc["B", "change_pct"], -100)
        self.assertAlmostEqual(glucose.loc["C", "change_pct"], 200)
        missing = values[(values.phase == "exp") & values.parameter.isin([c.MU, c.QLAC_PMOL])]
        self.assertTrue(missing.change_pct.isna().all())
        self.assertTrue((missing.status == "unstable_reference").all())
        spec = heatmap["plots"]["Change_vs_control"]
        self.assertTrue(any(shape["type"] == "line" for shape in spec["layout"]["shapes"]))
        self.assertTrue(any(200 in row for row in spec["traces"][0]["z"]))

    def test_measured_sample_integral_is_separate_from_biological_integral(self):
        c.run_analysis("t_hr,Clone,Rep,VCD,Vol_mL,is_post_feed,Glc_g_L\n"
                       "0,A,1,1000000,100,FALSE,5\n"
                       "24,A,1,2000000,100,FALSE,4\n"
                       "24,A,1,1000000,200,TRUE,2\n"
                       "48,A,1,3000000,200,FALSE,1\n", use_volume=True, fluor_channels="")
        before = c._state["df"].copy(deep=True)
        last = before[before.t_hr == 48].iloc[0]
        self.assertAlmostEqual(last[c.IVCD_MEASURED], 96e6)
        self.assertAlmostEqual(last[c.IVCD_CUM], 84e6)
        request = {"settings": {"control": "A", "stats_enabled": False, "alpha": .05, "ivcd_basis": "measured"},
                   "windows": {"exp": {"start": 0, "end": 24}, "stat": {"start": 24, "end": 48},
                               "heatmap": {"mode": "relative", "phase": "exp"}}}
        response = c.update_comparison_views_json(json.dumps(request))
        spec = response["plots"]["scatter"]["16_IVCD"]
        self.assertEqual(spec["traces"][0]["y"][-1], 96e6)
        pd.testing.assert_frame_equal(before, c._state["df"])


if __name__ == "__main__":
    unittest.main()
