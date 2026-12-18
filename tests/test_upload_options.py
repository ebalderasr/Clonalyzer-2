import csv
import io
import unittest

import numpy as np
import pandas as pd

import clonalyzer as c


def csv_data(rows):
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue()


def culture_rows():
    rows = []
    for time, post, cells, glucose, volume, gfp in [
        (0, False, 1e6, 5, 100, 10),
        (72, False, 2e6, 4, 100, 20),
        (72, True, 1e6, 2, 200, ""),
        (96, False, 2e6, 1, 200, 30),
    ]:
        rows.append({"t_hr": time, "Clone": "A", "Rep": "1", "is_post_feed": post,
                     "VCD": cells, "Glc_g_L": glucose, "Vol_mL": volume, "Vol_Removed_mL": 0,
                     "GFP_mean": gfp, "GFP_std": 1, "TMRM_mean": 100, "TMRM_std": 2})
    return rows


class UploadOptionTests(unittest.TestCase):
    def test_disabled_cytometry_ignores_even_invalid_fluorescence_values(self):
        rows = culture_rows()
        rows[1]["GFP_mean"] = "not measured"
        rows[1]["TMRM_std"] = "instrument error"
        result = c.run_analysis(csv_data(rows), fluor_channels="")
        processed = pd.read_csv(io.StringIO(result["processed_csv"]))
        self.assertFalse(result["info"]["cytometry_requested"])
        self.assertEqual(result["info"]["active_fluor"], [])
        self.assertFalse(any(col in processed for col in c.OPTIONAL_COLS))
        self.assertFalse(any(col in dict((col, label) for label, col in result["avail_cols"])
                             for col in ["GFP_mean", c.DGFP, "TMRM_mean", c.DTMRM]))
        self.assertNotIn("17_GFP", result["plots"]["scatter"])
        with self.assertRaisesRegex(ValueError, "GFP_mean"):
            c.run_analysis(csv_data(rows), fluor_channels="GFP")

    def test_only_selected_cytometry_channels_are_processed(self):
        rows = culture_rows()
        rows[1]["TMRM_mean"] = "bad value in an unselected channel"
        result = c.run_analysis(csv_data(rows), fluor_channels="GFP")
        processed = pd.read_csv(io.StringIO(result["processed_csv"]))
        self.assertEqual(result["info"]["active_fluor"], ["GFP"])
        self.assertIn(c.DGFP, processed)
        self.assertIn("GFP_std", processed)
        self.assertNotIn("TMRM_mean", processed)
        self.assertNotIn(c.DTMRM, processed)
        self.assertIn("17_GFP", result["plots"]["scatter"])
        self.assertNotIn("18_TMRM", result["plots"]["scatter"])
        self.assertFalse(any("TMRM" in name for name in result["plots"]["correlations"]))

    def test_selected_channel_without_data_is_reported(self):
        rows = culture_rows()
        for row in rows:
            row["GFP_mean"] = ""
        result = c.run_analysis(csv_data(rows), fluor_channels="GFP")
        self.assertTrue(result["info"]["cytometry_requested"])
        self.assertEqual(result["info"]["active_fluor"], [])
        self.assertTrue(any("no hay mediciones" in note for note in result["info"]["warnings"]))

    def test_matching_manual_and_detected_feed_times_have_identical_kinetics(self):
        text = csv_data(culture_rows())
        automatic = c.run_analysis(text, fluor_channels="")
        manual = c.run_analysis(text, fluor_channels="", feed_start_hr=72)
        pd.testing.assert_frame_equal(pd.read_csv(io.StringIO(automatic["processed_csv"])),
                                      pd.read_csv(io.StringIO(manual["processed_csv"])))
        self.assertEqual(automatic["info"]["feed_start_source"], "csv")
        self.assertEqual(manual["info"]["feed_start_source"], "manual")
        self.assertEqual(manual["info"]["feed_start_hr"], 72)
        self.assertEqual(manual["window_views"]["exp"]["config"]["end"], 96)

    def test_manual_feed_inside_an_unmeasured_interval_excludes_feed_input(self):
        result = c.run_analysis(csv_data(culture_rows()), fluor_channels="", feed_start_hr=60)
        processed = pd.read_csv(io.StringIO(result["processed_csv"]))
        unknown = processed.iloc[1]
        after_feed = processed.iloc[-1]
        self.assertEqual(unknown.calculation_basis, "feed_boundary_excluded")
        self.assertTrue(pd.isna(unknown[c.QGLC]))
        self.assertTrue(pd.isna(unknown[c.MU]))
        self.assertEqual(after_feed.calculation_basis, "mass_balance")
        self.assertAlmostEqual(after_feed[c.QGLC], 2000 / 3)
        self.assertTrue(pd.isna(after_feed[c.IVCD_CUM]))
        self.assertTrue(pd.isna(after_feed[c.C_CUM]))
        self.assertTrue(any("intervalos excluidos" in note for note in result["info"]["warnings"]))

    def test_manual_feed_at_pre_sample_requires_a_post_feed_baseline(self):
        rows = culture_rows()
        rows[2]["t_hr"] = 96
        rows[3]["t_hr"] = 120
        rows.insert(2, {**rows[1], "t_hr": 96, "VCD": 3e6, "Glc_g_L": 3})
        result = c.run_analysis(csv_data(rows), feed_start_hr=72, fluor_channels="")
        processed = pd.read_csv(io.StringIO(result["processed_csv"]))
        self.assertEqual(processed.iloc[1].calculation_basis, "concentration")
        self.assertEqual(processed.iloc[2].calculation_basis, "feed_boundary_excluded")
        self.assertEqual(processed.iloc[-1].calculation_basis, "mass_balance")

    def test_manual_feed_must_not_contradict_observed_post_feed_samples(self):
        with self.assertRaisesRegex(ValueError, "posterior.*post-feed"):
            c.run_analysis(csv_data(culture_rows()), feed_start_hr=96)
        for value in [-1, np.nan, np.inf]:
            with self.subTest(value=value), self.assertRaises(ValueError):
                c.run_analysis(csv_data(culture_rows()), feed_start_hr=value)

    def test_batch_ignores_hidden_fedbatch_setting(self):
        result = c.run_analysis(csv_data(culture_rows()), use_volume=False, feed_start_hr=-1)
        self.assertEqual(result["info"]["effective_mode"], "batch")
        self.assertEqual(result["info"]["feed_start_source"], "not_applicable")
        self.assertIsNone(result["info"]["feed_start_hr"])

    def test_manual_start_does_not_replace_feed_measurements(self):
        rows = culture_rows()
        for row in rows:
            row["is_post_feed"] = False
        with self.assertRaisesRegex(ValueError, "is_post_feed"):
            c.run_analysis(csv_data(rows), feed_start_hr=72)


if __name__ == "__main__":
    unittest.main()
