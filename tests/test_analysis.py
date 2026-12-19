import csv
import io
import json
import math
import unittest

import numpy as np
import pandas as pd

import clonalyzer as c


def dataset(rows, delimiter=",", metadata=False):
    columns = list(dict.fromkeys(key for row in rows for key in row))
    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=columns, delimiter=delimiter)
    if metadata:
        writer.writerow({col: "description" for col in columns})
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue()


def sample(t, **values):
    return dict(t_hr=t, Clone="001", Rep="R01", VCD=1e6,
                is_post_feed=False, Glc_g_L=5, Lac_g_L=1, Gln_mM=1,
                Glu_mM=1, rP_mg_L=1, **values)


class AnalysisTests(unittest.TestCase):
    def test_header_and_decimal_detection_preserves_identifiers(self):
        for delimiter in [",", ";", "\t"]:
            for metadata in [False, True]:
                text = "\ufeff" + dataset([
                    {"t_hr": "0", "Clone": "001", "Rep": "01", "VCD": "1,5"},
                    {"t_hr": "24", "Clone": "001", "Rep": "01", "VCD": "2,5"},
                ], delimiter, metadata)
                df = c._load(text, skip_first_row=not metadata)
                self.assertEqual(df.VCD.tolist(), [1.5, 2.5])
                self.assertEqual(df.Clone.tolist(), ["001", "001"])
                self.assertEqual(df.Rep.tolist(), ["01", "01"])

    def test_optional_measurements_do_not_block_analysis(self):
        result = c.run_analysis("t_hr,Clone,Rep,VCD\n0,A,r1,1000000\n24,A,r1,2000000\n")
        self.assertIn("01_VCD", result["plots"]["lines"])
        self.assertNotIn("13_qP", result["plots"]["lines"])
        self.assertTrue(result["info"]["warnings"])
        json.dumps(result, allow_nan=False)

    def test_invalid_values_and_ambiguous_duplicates_are_rejected(self):
        for value in ["oops", "inf", "-1", ""]:
            with self.subTest(value=value), self.assertRaises(ValueError):
                c._load(f"t_hr,Clone,Rep,VCD\n0,A,1,{value}\n")
        with self.assertRaisesRegex(ValueError, "Duplicate samples"):
            c._load(dataset([sample(0), sample(0)]))
        row = sample(0)
        row["is_post_feed"] = "maybe"
        with self.assertRaisesRegex(ValueError, "is_post_feed"):
            c._load(dataset([row]))

    def test_sampling_without_metabolism_has_zero_specific_rates(self):
        for after in [False, True]:
            rows = [sample(0), sample(0), sample(24)]
            rows[1]["is_post_feed"] = True
            for row in rows:
                row.update(Vol_mL=100, Vol_Removed_mL=0)
            rows[2].update(Vol_mL=90 if after else 100, Vol_Removed_mL=10)
            # Reverse the input, including the pair at t=0.
            df = c._load(dataset(rows[::-1]))
            kin = c._compute(df, 0, 96, volume_after_sampling=after)
            for metric in [c.MU, c.QGLC, c.QLAC, c.QP, c.QGLN_D, c.QGLU_D]:
                self.assertAlmostEqual(kin.iloc[-1][metric], 0)
            self.assertAlmostEqual(kin.iloc[-1][c.ITVC_CUM], 2.4e9)
            carbon = c._add_carbon_metrics(kin)
            self.assertAlmostEqual(carbon.iloc[-1][c.C_CUM], 0)
            self.assertTrue(kin.loc[kin[c.FEED_COL], c.QGLC].isna().all())

    def test_batch_unit_conversion(self):
        rows = [sample(0), sample(24)]
        rows[1].update(Glc_g_L=4, rP_mg_L=2, Gln_mM=0)
        df = c._compute(c._load(dataset(rows)), 0, 96, use_volume=False)
        self.assertAlmostEqual(df.iloc[-1][c.QGLC], 1000)
        self.assertAlmostEqual(df.iloc[-1][c.QGLC_PMOL], 1000 / c.MW_GLC)
        self.assertAlmostEqual(df.iloc[-1][c.QP], 1)
        self.assertAlmostEqual(df.iloc[-1][c.QGLN_D], 1)

    def test_mu_summary_excludes_feed_dilution(self):
        rows = [sample(0), sample(24), sample(24), sample(48)]
        for row in rows:
            row["Vol_mL"] = 100
        rows[1]["VCD"] = 2e6
        rows[2].update(is_post_feed=True, Vol_mL=200)
        rows[3].update(VCD=2e6, Vol_mL=200)
        kin = c._add_carbon_metrics(c._compute(c._load(dataset(rows)), 0, 48))
        summary = c._summarise(kin)
        self.assertAlmostEqual(summary.iloc[0].mu_exp, math.log(2) / 24)
        self.assertEqual(summary.iloc[0].mu_exp_n_intervals, 2)

    def test_summary_weights_time_and_excludes_boundary_crossing(self):
        rows = [sample(0), sample(12), sample(48)]
        rows[1]["Glc_g_L"] = 4
        rows[2]["Glc_g_L"] = 3
        kin = c._add_carbon_metrics(c._compute(c._load(dataset(rows)), 0, 48, use_volume=False))
        summary = c._summarise(kin).iloc[0]
        self.assertAlmostEqual(summary.qGlc_pmol_exp, 1000 / c.MW_GLC)
        self.assertEqual(summary.qGlc_pmol_exp_coverage_h, 48)
        kin = c._add_carbon_metrics(c._compute(c._load(dataset(rows)), 6, 48, use_volume=False))
        summary = c._summarise(kin).iloc[0]
        self.assertEqual(summary.qGlc_pmol_exp_n_intervals, 1)
        self.assertEqual(summary.qGlc_pmol_exp_coverage_h, 36)

    def test_missing_measurements_are_not_imputed(self):
        rows = [sample(0), sample(24), sample(48)]
        rows[0]["GFP_mean"] = 100
        rows[1]["GFP_mean"] = ""
        rows[2]["GFP_mean"] = 300
        rows[1]["Gln_mM"] = ""
        df = c._load(dataset(rows))
        self.assertTrue(pd.isna(df.iloc[1].GFP_mean))
        kin = c._add_carbon_metrics(c._compute(df, 0, 96))
        self.assertTrue(kin[c.DGFP].isna().all())
        self.assertTrue(kin[c.QC_SPEC].isna().all())

    def test_empty_window_and_constant_correlations(self):
        text = dataset([sample(0), sample(24)])
        result = c.run_analysis(text, 48, 96)
        self.assertEqual(result["plots"]["bars"], {})
        self.assertTrue(any("complete intervals" in w for w in result["info"]["warnings"]))
        self.assertTrue(result["plots"]["correlations"])
        for plot in result["plots"]["correlations"].values():
            self.assertFalse(any(t["mode"] == "lines" for t in plot["traces"]))

    def test_fedbatch_requires_volume_and_valid_window(self):
        rows = [sample(0), sample(24)]
        rows[1]["is_post_feed"] = True
        result = c.run_analysis(dataset(rows))
        self.assertEqual(result["info"]["effective_mode"], "batch")
        self.assertTrue(any("Vol_mL" in w for w in result["info"]["mode_warnings"]))
        for row in rows:
            row["Vol_mL"] = ""
        with self.assertRaisesRegex(ValueError, "Vol_mL"):
            c.run_analysis(dataset(rows))
        for start, end in [(0, 0), (20, 10), (-1, 10), (0, np.inf)]:
            with self.assertRaises(ValueError):
                c.run_analysis(dataset([sample(0), sample(24)]), start, end)

    def test_unknown_carbon_interval_keeps_cumulative_unknown(self):
        rows = [sample(0), sample(24), sample(48), sample(72)]
        for row in rows:
            row["Vol_mL"] = 100
        rows[1]["Gln_mM"] = ""
        kin = c._add_carbon_metrics(c._compute(c._load(dataset(rows)), 0, 96))
        self.assertEqual(kin.iloc[0][c.C_CUM], 0)
        self.assertTrue(kin.iloc[1:][c.C_CUM].isna().all())
        self.assertTrue(pd.notna(kin.iloc[-1][c.QC_SPEC]))

    def test_same_variable_correlation_and_axis_validation(self):
        c.run_analysis(dataset([sample(0), sample(24)]))
        self.assertTrue(c.make_custom_correlation("VCD", "VCD"))
        with self.assertRaisesRegex(ValueError, "minimum"):
            c.make_multi_axis_timeseries("001", '["VCD", "Glc_g_L"]', '[[10, 1], [null, null]]')

    def test_removed_volume_without_reactor_volume_does_not_crash(self):
        rows = [sample(0), sample(24)]
        for row in rows:
            row[c.REMOVED_COL] = 1
        result = c.run_analysis(dataset(rows), volume_after_sampling=False)
        self.assertEqual(result["info"]["scenario"], c.SCENARIO_CONST)


if __name__ == "__main__":
    unittest.main()
