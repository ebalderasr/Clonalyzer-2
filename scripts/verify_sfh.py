"""Read-only numerical comparison against a cho-fedbatch-sfh checkout.

Run with a Python environment containing numpy, pandas and scipy:
  python scripts/verify_sfh.py /path/to/cho-fedbatch-sfh --output-dir /tmp/sfh-audit
"""
import argparse
import importlib.util
import io
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
import clonalyzer as c

PAIRS = [("mu_por_hora", c.MU, 1.), ("qglc_pmol_cel_dia", c.QGLC_PMOL, 1.),
         ("qlac_pmol_cel_dia", c.QLAC_PMOL, 1.), ("qgln_pmol_cel_dia", c.QGLN_D, 1.),
         ("qglu_pmol_cel_dia", c.QGLU_D, 1.),
         ("y_lac_glc_mol_mol", c.Y_LG, c.MW_GLC / c.MW_LAC),
         ("y_glu_gln_mol_mol", c.Y_GQ, 1.)]
SETTINGS = {"settings": {"control": "WT", "stats_enabled": True, "alpha": .05, "test_method": "anova_tukey"},
            "windows": {"exp": {"start": 0, "end": 72, "growth_method": "log_linear", "growth_start": 0, "growth_end": 96},
                        "stat": {"start": 96, "end": 288, "growth_method": "log_linear", "growth_start": 96, "growth_end": 288},
                        "heatmap": {"mode": "relative", "phase": "exp"}}}


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def verify(root, output):
    root, output = Path(root).resolve(), Path(output).resolve()
    source = (root / "resultados/cinetica_formato_clonalyzer.csv").read_text()
    initial = c.run_analysis(source, use_volume=True, fluor_channels="")
    intervals = c._state["df"].copy()
    response = c.update_comparison_views_json(json.dumps(SETTINGS))
    sys.path.insert(0, str(root / "scripts"))
    adapter = load_module("sfh_input", root / "scripts/clonalyzer.py")
    rates = load_module("sfh_rates", root / "scripts/06_tasas.py")
    rates.VENTANAS["estacionaria"] = (96., 288.)
    expected = pd.DataFrame([row for _, group in adapter.leer().groupby("id_cultivo")
                             for row in rates.intervalos_de_cultivo(group)])
    expected["Clone"] = expected.linea.str.removeprefix("clona_")
    expected["Rep"] = expected.replica.astype(str)
    joined = expected.merge(intervals, left_on=["Clone", "Rep", "t_ini_h", "t_fin_h"],
                            right_on=["Clone", "Rep", c.INTERVAL_START, "t_hr"], validate="one_to_one")
    assert len(joined) == len(expected) == 129
    errors = {}
    for name, column, scale in PAIRS[:5]:
        np.testing.assert_allclose(joined[column] * scale, joined[name], rtol=1e-12, atol=1e-12, equal_nan=True)
        errors[name] = float((joined[column] * scale - joined[name]).abs().max())
    phase_ref = pd.read_csv(root / "resultados/tasas_por_fase.csv")
    phase_ref["Clone"] = phase_ref.linea.str.removeprefix("clona_")
    phase_ref["Rep"] = phase_ref.replica.astype(str)
    phase_rows = []
    for slot, phase in [("exp", "exponencial"), ("stat", "estacionaria")]:
        view = response["window_views"][slot]
        actual = pd.read_csv(io.StringIO(view["summary_csv"]), dtype={"Rep": str}, float_precision="round_trip").set_index(["Clone", "Rep"])
        reference = phase_ref[phase_ref.fase == phase].set_index(["Clone", "Rep"])
        np.testing.assert_allclose(actual[f"{c.MU}_r2"].reindex(reference.index), reference.r2_mu,
                                   atol=5.01e-7, rtol=0, equal_nan=True)
        np.testing.assert_array_equal(actual[f"{c.MU}_n_points"].reindex(reference.index), reference.n_puntos_mu)
        for name, column, scale in PAIRS:
            values = actual[column].reindex(reference.index) * scale
            np.testing.assert_allclose(values, reference[name], atol=5.01e-7, rtol=0, equal_nan=True)
            for (clone, rep), value in values.items():
                target = reference.loc[(clone, rep), name]
                phase_rows.append({"phase": slot, "clone": clone, "rep": rep, "parameter": name,
                                   "clonalyzer": c._v(value), "reference": c._v(target),
                                   "abs_error": c._v(abs(value - target))})
    phase_table = pd.DataFrame(phase_rows)
    heat = pd.read_csv(io.StringIO(response["window_views"]["heatmap"]["heatmap_csv"]))
    heat_ref = pd.read_csv(root / "resultados/cambio_vs_wt.csv")
    metric_map = {name: column for name, column, _ in PAIRS}
    heat_ref["parameter"] = heat_ref.parametro.map(metric_map)
    heat_ref["clone"] = heat_ref.clona.str.removeprefix("clona_")
    heat_ref["phase"] = heat_ref.fase.map({"exponencial": "exp", "estacionaria": "stat"})
    heat_comparison = heat.merge(heat_ref, on=["phase", "parameter", "clone"], validate="one_to_one")
    assert len(heat_comparison) == 36
    np.testing.assert_allclose(heat_comparison.change_pct, heat_comparison.cambio_pct, atol=.01, rtol=0, equal_nan=True)
    assert (heat_comparison.change_pct.isna() == heat_comparison.cambio_pct.isna()).all()
    finite = heat_comparison.change_pct.notna()
    np.testing.assert_array_equal(np.round(heat_comparison.loc[finite, "change_pct"]),
                                  np.round(heat_comparison.loc[finite, "cambio_pct"]))
    assert (heat_comparison.significant == heat_comparison.significativo).all()
    stats_ref = pd.read_csv(root / "resultados/estadistica_tasas.csv")
    stats_rows = []
    for slot, phase in [("exp", "exponencial"), ("stat", "estacionaria")]:
        comparisons = response["window_views"][slot]["statistics"]
        for name, column, _ in PAIRS:
            for row in comparisons:
                if row["parameter"] != column:
                    continue
                clone = "clona_" + row["clone"]
                match = stats_ref[(stats_ref.fase == phase) & (stats_ref.parametro == name) &
                                  (stats_ref.comparacion == f"{clone} vs WT")]
                if match.empty:
                    assert row["p_adjusted"] is None
                    continue
                expected_p = float(match.p_tukey.iloc[0])
                quantum = .5 * 10 ** (np.floor(np.log10(abs(expected_p))) - 3) if expected_p else 0
                assert abs(row["p_adjusted"] - expected_p) <= quantum + 1e-12
                stats_rows.append({"phase": slot, "parameter": name, "clone": row["clone"],
                                   "clonalyzer_p": row["p_adjusted"], "reference_p": expected_p,
                                   "significant": row["significant"]})
    # Audit the descriptive growth table too. Its IVCD intentionally includes
    # measured endpoints across feeding, unlike the biological-interval integral.
    parameters = pd.read_csv(root / "resultados/parametros.csv")
    descriptive_rows = []
    for row in parameters.itertuples():
        clone, rep = row.linea.removeprefix("clona_"), str(row.replica)
        group = intervals[(intervals.Clone == clone) & (intervals.Rep == rep) & ~intervals[c.FEED_COL]]
        common = group[group.t_hr <= 288].sort_values("t_hr")
        ivcd_measured = float(common.loc[common.t_hr == 288, c.IVCD_MEASURED].iloc[0] / 24e6)
        ivcd_biological = float(common.loc[common.t_hr == 288, c.IVCD_CUM].iloc[0] / 24e6)
        np.testing.assert_allclose(ivcd_measured, row.ivcd_millones_dia_ml, atol=5.01e-5, rtol=0)
        final = common[common.t_hr == 288].iloc[0]
        for value, target in [(group.VCD.max()/1e6, row.xv_max_millones_ml),
                              (final.Viab_pct, row.viabilidad_dia12_pct), (final.Lac_g_L, row.lactato_dia12_g_l)]:
            np.testing.assert_allclose(value, target, atol=5.01e-5, rtol=0)
        descriptive_rows.append({"clone": clone, "rep": rep, "reference_ivcd": row.ivcd_millones_dia_ml,
                                 "measured_endpoint_ivcd": ivcd_measured, "biological_interval_ivcd": ivcd_biological,
                                 "biological_difference_pct": 100*(ivcd_biological/ivcd_measured-1)})
    output.mkdir(parents=True, exist_ok=True)
    phase_table.to_csv(output / "phase_comparison.csv", index=False)
    heat_comparison.to_csv(output / "heatmap_comparison.csv", index=False)
    pd.DataFrame(stats_rows).to_csv(output / "tukey_comparison.csv", index=False)
    pd.DataFrame(descriptive_rows).to_csv(output / "ivcd_comparison.csv", index=False)
    report = {"input_rows": initial["info"]["n_rows"], "cultures": len(parameters), "intervals_compared": len(joined),
              "max_interval_abs_errors": errors, "phase_values_compared": len(phase_rows),
              "max_phase_abs_error": float(phase_table.abs_error.max()), "phase_csv_tolerance": 5.01e-7,
              "tukey_comparisons": len(stats_rows), "heatmap_cells": len(heat_comparison),
              "heatmap_masked_cells": int((~finite).sum()), "heatmap_significance_matches": bool((heat_comparison.significant == heat_comparison.significativo).all()),
              "heatmap_displayed_integers_match": True,
              "max_heatmap_difference_percentage_points": float((heat_comparison.change_pct-heat_comparison.cambio_pct).abs().max()),
              "heatmap_rounding_note": "SFH reads phase values rounded to six decimals. Clonalyzer retains full precision.",
              "ivcd_definition_difference_pct": [float(min(row["biological_difference_pct"] for row in descriptive_rows)),
                                                  float(max(row["biological_difference_pct"] for row in descriptive_rows))],
              "settings": SETTINGS, "status": "kinetic summaries, Tukey comparisons and displayed heatmap reproduced"}
    (output / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(json.dumps(report, indent=2, allow_nan=False))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference_repo", type=Path)
    parser.add_argument("--output-dir", type=Path, default=Path("/tmp/clonalyzer-sfh-audit"))
    args = parser.parse_args()
    verify(args.reference_repo, args.output_dir)
