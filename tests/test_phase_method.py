"""El selector de método para condensar una fase a partir de sus intervalos.

Las dos opciones tienen que seguir dando resultados DISTINTOS y cada una el
suyo. Si alguien unifica las ramas por simplificar, estas pruebas lo paran:
sin ellas, el selector podría quedarse en la interfaz sin hacer nada y nadie se
enteraría hasta comparar números a mano.
"""
import math
import unittest

import clonalyzer as c
from test_analysis import dataset, sample


def kinetics(rows, **options):
    return c._add_carbon_metrics(c._compute(c._load(dataset(rows)), 0, 96, **options))


def densidad_decreciente():
    """Un cultivo que decae: la exposición celular por hora cambia entre
    intervalos, que es la única condición para que los dos métodos difieran."""
    rows = [sample(0), sample(24), sample(48)]
    for row, density, glucose in zip(rows, [4e6, 2e6, 1e6], [5, 4, 3]):
        row.update(VCD=density, Glc_g_L=glucose)
    return rows


class PhaseMethodTests(unittest.TestCase):
    def test_integral_is_the_default(self):
        kin = kinetics(densidad_decreciente(), use_volume=False)
        self.assertEqual(kin.attrs["phase_method"], c.PHASE_INTEGRAL)
        self.assertEqual(c._summarise_window(kin, 0, 48).iloc[0][f"{c.QGLC_PMOL}_estimator"],
                         "integral_ratio")

    def test_duration_weighted_reproduces_the_mean_of_the_intervals(self):
        kin = kinetics(densidad_decreciente(), use_volume=False,
                       phase_method=c.PHASE_DURATION)
        summary = c._summarise_window(kin, 0, 48).iloc[0]
        # Los dos intervalos duran lo mismo, así que el promedio pesado por
        # duración es el promedio simple de sus tasas.
        self.assertAlmostEqual(summary[c.QGLC_PMOL], kin[c.QGLC_PMOL].mean())
        self.assertEqual(summary[f"{c.QGLC_PMOL}_estimator"], "duration_weighted")

    def test_the_two_methods_disagree_and_only_the_integral_closes_the_balance(self):
        rows = densidad_decreciente()
        integral = c._summarise_window(
            kinetics(rows, use_volume=False), 0, 48).iloc[0]
        pesado = c._summarise_window(
            kinetics(rows, use_volume=False, phase_method=c.PHASE_DURATION), 0, 48).iloc[0]
        self.assertNotAlmostEqual(integral[c.QGLC_PMOL], pesado[c.QGLC_PMOL])

        # La prueba que decide cuál es correcto: la tasa multiplicada por la
        # exposición celular de la fase tiene que devolver los 2 g/L de glucosa
        # que el cultivo consumió de verdad.
        exposicion = integral[f"{c.QGLC_PMOL}_cell_integral"]
        self.assertAlmostEqual(integral[c.QGLC_PMOL] * c.MW_GLC / 24e12 * exposicion, 2)
        self.assertNotAlmostEqual(pesado[c.QGLC_PMOL] * c.MW_GLC / 24e12 * exposicion, 2,
                                  places=3)

    def test_mu_is_duration_weighted_under_both_methods(self):
        """µ no es un balance sobre una cantidad consumida, así que no tiene
        forma integral que elegir. Las dos opciones deben darle lo mismo."""
        rows = densidad_decreciente()
        for metodo in c.PHASE_METHODS:
            summary = c._summarise_window(
                kinetics(rows, use_volume=False, phase_method=metodo), 0, 48).iloc[0]
            self.assertAlmostEqual(summary[c.MU], -math.log(2) / 24)
            self.assertEqual(summary[f"{c.MU}_estimator"], "duration_weighted")

    def test_the_selector_works_in_batch_mode_too(self):
        """No es una opción de lote alimentado. La diferencia la causa que la
        exposición celular por hora cambie entre intervalos, no la alimentación,
        así que aquí se comprueba en lote, sin volumen ninguno."""
        rows = densidad_decreciente()
        integral = c._summarise_window(kinetics(rows, use_volume=False), 0, 48).iloc[0]
        pesado = c._summarise_window(
            kinetics(rows, use_volume=False, phase_method=c.PHASE_DURATION), 0, 48).iloc[0]
        diferencia = abs(pesado[c.QGLC_PMOL] - integral[c.QGLC_PMOL]) / integral[c.QGLC_PMOL]
        self.assertGreater(diferencia, 0.01)

    def test_an_unknown_method_is_refused_instead_of_silently_ignored(self):
        with self.assertRaises(ValueError):
            kinetics(densidad_decreciente(), use_volume=False, phase_method="promedio")


    def test_notes_and_settings_name_the_method_used(self):
        text = dataset(densidad_decreciente())
        for method, estimator, present, absent in [
            (c.PHASE_INTEGRAL, "integral_balance_SFH", "total balance / cell integral", "does not close"),
            (c.PHASE_DURATION, "duration_weighted_interval_mean", "does not close", "total balance / cell integral")]:
            with self.subTest(method=method):
                result = c.run_analysis(text, use_volume=False, phase_method=method)
                self.assertEqual(result["info"]["phase_method"], method)
                self.assertEqual(result["info"]["phase_estimator"], estimator)
                for slot, view in result["window_views"].items():
                    self.assertEqual(view["config"]["phase_estimator"], estimator)
                    if slot != "heatmap":  # the relative heatmap explains its own formula
                        self.assertIn(present, view["notes"][0])
                    self.assertNotIn(absent, " ".join(view["notes"]))
                integral_warning = any("Integral phase" in w for w in result["info"]["warnings"])
                self.assertEqual(integral_warning, method == c.PHASE_INTEGRAL)

    def test_log_linear_notes_do_not_claim_weighted_growth(self):
        for method in c.PHASE_METHODS:
            with self.subTest(method=method):
                c.run_analysis(dataset(densidad_decreciente()), use_volume=False, phase_method=method)
                notes = c.make_window_view(0, 48, growth_method="log_linear")["notes"]
                self.assertNotIn("μ and the cytometry", notes[0])
                self.assertTrue(any(n.startswith("μ: regression") for n in notes))


if __name__ == "__main__":
    unittest.main()
