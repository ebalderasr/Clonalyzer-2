import io
import math
import unittest

import numpy as np
import pandas as pd

import clonalyzer as c
from test_analysis import dataset, sample


def kinetics(rows, **options):
    return c._add_carbon_metrics(c._compute(c._load(dataset(rows)), 0, 96, **options))


class IntegralSummaryTests(unittest.TestCase):
    def test_declining_density_rate_closes_balance_while_mu_and_fluorescence_use_time(self):
        rows = [sample(0), sample(24), sample(48)]
        for row, density, glucose, fluorescence in zip(rows, [4e6, 2e6, 1e6], [5, 4, 3], [100, 124, 172]):
            row.update(VCD=density, Glc_g_L=glucose, GFP_mean=fluorescence)
        kin = kinetics(rows, use_volume=False)
        summary = c._summarise_window(kin, 0, 48).iloc[0]
        expected = 2 / 108e9 * 24e12 / c.MW_GLC
        self.assertAlmostEqual(summary[c.QGLC_PMOL], expected)
        self.assertNotAlmostEqual(summary[c.QGLC_PMOL], kin[c.QGLC_PMOL].mean())
        reconstructed = summary[c.QGLC_PMOL] * c.MW_GLC / 24e12 * summary[f"{c.QGLC_PMOL}_cell_integral"]
        self.assertAlmostEqual(reconstructed, 2)
        self.assertEqual(summary["phase_cell_integral_units"], "cells*h/L")
        self.assertAlmostEqual(summary[c.MU], -math.log(2) / 24)
        self.assertAlmostEqual(summary[c.DGFP], 1.5)
        self.assertEqual(summary[f"{c.DGFP}_estimator"], "duration_weighted")

    def test_mixed_window_uses_one_amount_basis_and_supplied_postfeed_measurement(self):
        rows = [sample(0), sample(24), sample(24), sample(48), sample(72)]
        for row, volume, glucose, density in zip(rows, [100, 90, 200, 200, 200],
                                                [5, 4, 8, 7, 6], [1e6, 2e6, 1e6, 2e6, 1e6]):
            row.update(Vol_mL=volume, Glc_g_L=glucose, VCD=density)
        rows[2][c.FEED_COL] = True
        kin = kinetics(rows, use_volume=True)
        summary = c._summarise_window(kin, 0, 72).iloc[0]
        # Initial concentration estimate: 1 g/L × 0.095 L. Later: 0.2 g each.
        expected_mass = .095 + .2 + .2
        expected_integral = 3.36e9 + 7.2e9 + 7.2e9
        self.assertEqual(kin.loc[2, "Glc_g_L"], 8)  # measured value, not a dilution estimate
        self.assertTrue(pd.isna(kin.loc[2, c.D_GLC]))
        self.assertEqual(kin[c.BALANCE_BASIS].unique().tolist(), ["amount"])
        self.assertEqual(summary[f"{c.QGLC_PMOL}_n_intervals"], 3)
        self.assertAlmostEqual(summary[f"{c.QGLC_PMOL}_balance_total"], expected_mass)
        self.assertAlmostEqual(summary[f"{c.QGLC_PMOL}_cell_integral"], expected_integral)
        self.assertAlmostEqual(summary[c.QGLC_PMOL], expected_mass / expected_integral * 24e12 / c.MW_GLC)
        self.assertEqual(summary["phase_cell_integral_units"], "cells*h")

    def test_phase_yield_is_ratio_of_totals_including_signed_changes(self):
        rows = [sample(0), sample(24), sample(48)]
        for row, glucose, lactate in zip(rows, [5, 4, 4.5], [1, 2, 3]):
            row.update(Glc_g_L=glucose, Lac_g_L=lactate)
        kin = kinetics(rows, use_volume=False)
        summary = c._summarise_window(kin, 0, 48).iloc[0]
        self.assertTrue(pd.isna(kin.loc[2, c.Y_LG]))  # glucose rose
        self.assertAlmostEqual(summary[c.Y_LG], 2 / .5)
        self.assertAlmostEqual(summary[f"{c.Y_LG}_denominator_total"], .5)
        self.assertAlmostEqual(summary[f"{c.Y_LG}_denominator_threshold"], .2)
        self.assertEqual(summary[f"{c.Y_LG}_n_intervals"], 2)

    def test_missing_product_uses_paired_yield_totals_and_metric_specific_exposure(self):
        rows = [sample(0), sample(24), sample(48)]
        for row, density, glucose, lactate in zip(rows, [4e6, 2e6, 1e6], [5, 4, 1], [1, 3, ""]):
            row.update(VCD=density, Glc_g_L=glucose, Lac_g_L=lactate)
        summary = c._summarise_window(kinetics(rows, use_volume=False), 0, 48).iloc[0]
        self.assertAlmostEqual(summary[c.Y_LG], 2)
        self.assertEqual(summary[f"{c.Y_LG}_coverage_h"], 24)
        self.assertEqual(summary[f"{c.QLAC_PMOL}_cell_integral"], 72e9)
        self.assertEqual(summary[f"{c.QGLC_PMOL}_cell_integral"], 108e9)
        self.assertAlmostEqual(summary[c.QLAC_PMOL], 2 / 72e9 * 24e12 / c.MW_LAC)

    def test_product_carbon_and_cell_yields_use_their_integral_or_paired_totals(self):
        rows = [sample(0), sample(24), sample(48)]
        for row, density, glucose, glutamine, lactate, glutamate, product in zip(
                rows, [4e6, 2e6, 1e6], [5, 4, 3], [1, .8, .6], [1, 2, 1], [1, 2, 3], [1, 3, 7]):
            row.update(VCD=density, Glc_g_L=glucose, Gln_mM=glutamine,
                       Lac_g_L=lactate, Glu_mM=glutamate, rP_mg_L=product)
        summary = c._summarise_window(kinetics(rows, use_volume=False), 0, 48).iloc[0]
        self.assertAlmostEqual(summary[c.QP], 6 / 108e9 * 24e9)
        carbon_pmol = 6 * 2 * 1e12 / c.MW_GLC + 5 * .4 * 1e9 + 3 * 1e12 / c.MW_LAC
        self.assertAlmostEqual(summary[c.QC_SPEC], carbon_pmol / 108e9 * 24)
        self.assertAlmostEqual(summary[c.Y_XG], -3e9 / (2 * 1000 / c.MW_GLC))
        self.assertAlmostEqual(summary[c.Y_XE], -3e9 / 2)

    def test_small_consumption_masks_yields_but_preserves_rates_and_audit_coverage(self):
        rows = [sample(0), sample(24), sample(48)]
        for row, glucose, glutamine, glutamate in zip(rows, [5, 4.92, 4.84], [0.07, .06, .05], [1, 2, 3]):
            row.update(Glc_g_L=glucose, Gln_mM=glutamine, Glu_mM=glutamate)
        kin = kinetics(rows, use_volume=False)
        summary = c._summarise_window(kin, 0, 48).iloc[0]
        self.assertTrue(kin[c.Y_GQ].isna().all())
        self.assertTrue(pd.isna(summary[c.Y_GQ]))
        self.assertTrue(pd.isna(summary[c.Y_LG]))
        self.assertTrue(np.isfinite(summary[c.QGLN_D]))
        self.assertEqual(summary[f"{c.Y_GQ}_n_intervals"], 2)
        self.assertEqual(summary[f"{c.Y_GQ}_coverage_h"], 48)
        self.assertAlmostEqual(summary[f"{c.Y_GQ}_denominator_threshold"], .1)
        custom = kinetics(rows, use_volume=False, min_delta_glutamine=.005)
        self.assertAlmostEqual(c._summarise_window(custom, 0, 48).iloc[0][c.Y_GQ], 100)

    def test_zero_limits_still_require_positive_net_consumption(self):
        rows = [sample(0), sample(24)]
        rows[1].update(Glc_g_L=6, Gln_mM=2, Glu_mM=2)
        kin = kinetics(rows, use_volume=False, min_delta_glucose=0, min_delta_glutamine=0)
        self.assertTrue(kin[[c.Y_LG, c.Y_GQ]].isna().all().all())
        summary = c._summarise_window(kin, 0, 24).iloc[0]
        self.assertTrue(pd.isna(summary[c.Y_GQ]))
        self.assertTrue(pd.isna(summary[c.Y_LG]))

    def test_variable_volume_thresholds_accumulate_with_phase_mean_volume(self):
        rows = [sample(0), sample(24), sample(24), sample(48)]
        for row, volume, glucose, glutamine in zip(rows, [100, 100, 200, 200], [5, 4, 8, 7], [1, .7, 2, 1.5]):
            row.update(Vol_mL=volume, Glc_g_L=glucose, Gln_mM=glutamine)
        rows[2][c.FEED_COL] = True
        summary = c._summarise_window(kinetics(rows, use_volume=True), 0, 48).iloc[0]
        self.assertAlmostEqual(summary[f"{c.Y_LG}_denominator_threshold"], .1 * .15 * 2)
        self.assertAlmostEqual(summary[f"{c.Y_GQ}_denominator_threshold"], .05 * .15 * 2)

    def test_limits_are_validated_and_exported_to_all_comparison_views(self):
        text = dataset([sample(0), sample(24), sample(48)])
        for value in [-1, np.nan, np.inf]:
            with self.assertRaisesRegex(ValueError, "thresholds"):
                c.run_analysis(text, min_delta_glucose=value)
        result = c.run_analysis(text, min_delta_glucose=.2, min_delta_glutamine=.03)
        self.assertEqual(result["info"]["yield_limits"]["min_delta_glucose_g_L"], .2)
        for view in result["window_views"].values():
            self.assertEqual(view["config"]["yield_limits"], result["info"]["yield_limits"])
            self.assertEqual(view["config"]["phase_estimator"], "integral_balance_SFH")
        summary = pd.read_csv(io.StringIO(result["summary_csv"]))
        self.assertIn("qGlc_pmol_exp_cell_integral", summary)
        self.assertIn("Y_Glu_Gln_exp_denominator_threshold", summary)


if __name__ == "__main__":
    unittest.main()
