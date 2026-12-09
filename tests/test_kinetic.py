from pathlib import Path
import shutil
import tempfile
import unittest

import numpy as np
import pandas as pd

from kinetic import Model, available_models, interpolate, load_model, predict, rootio
from kinetic.paths import DATA, FIT_REPOSITORY, MODELS
from kinetic.rootio import SPECTRUM_EDGES

REFERENCE = FIT_REPOSITORY / "data/processed/secondary/ArCF4_paper/gem_1bar/populations/ArCF4_secondary.csv"


def series(mixture, name, model):
    return [predict(path, model) for path in sorted((DATA / mixture / "secondary" / name).glob("*.root"))]


class ArCF4Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.gem_1bar = series("ArCF4", "gem_1bar", "ArCF4/v1")

    @unittest.skipUnless(REFERENCE.exists(), "ScintillationModel_RareGasMixtures not available")
    def test_populations_match_reference_table(self):
        ref = pd.read_csv(REFERENCE).set_index("file")
        for p in self.gem_1bar:
            ne = p.conditions["n_electrons"] / p.conditions["n_primaries"]
            self.assertAlmostEqual(ne, ref.loc[p.name, "ne"])
            for column in ("CF4", "CF3", "Ar_dbleStar", "Ar_3rd", "Ar_696", "Ar_750", "Ar_763"):
                self.assertAlmostEqual(p.populations[column], ref.loc[p.name, column], msg=f"{p.name} {column}")

    def test_yields_match_guide_ocw_optimum(self):
        # GEM 1 bar, gap 0.05 mm: (UV 200-400, VIS, IR) from the reference cache
        expected = {1.0: (0.033666, 0.134442, 0.124762),
                    5.0: (0.083487, 0.332142, 0.060295),
                    20.0: (0.103235, 0.404144, 0.025778)}
        for pct, (uv, vis, ir) in expected.items():
            y = interpolate(self.gem_1bar, pct).yields
            self.assertAlmostEqual(y["CF3_UV"] + y["CF4_plus"] + y["Ar_3rd"], uv, places=6)
            self.assertAlmostEqual(y["VIS_direct"] + y["VIS_ar"], vis, places=6)
            self.assertAlmostEqual(sum(y[f"IR_{line}"] for line in (696, 727, 750, 763, 772)), ir, places=6)

    def test_interpolation_hits_files(self):
        for p in self.gem_1bar:
            node = interpolate(self.gem_1bar, p.additive_pct).yields
            for key, value in p.yields.items():
                self.assertAlmostEqual(node[key], value, places=12)

    def test_windows_and_root_layout(self):
        p = self.gem_1bar[5]
        y = p.yields
        windows = p.windows().set_index("name")["yield"]
        self.assertAlmostEqual(windows["UV_200-400nm"], y["CF3_UV"] + y["CF4_plus"] + y["Ar_3rd"])
        self.assertAlmostEqual(windows["VIS_400-800nm"], y["VIS_direct"] + y["VIS_ar"] + windows["IR_lines"])
        self.assertAlmostEqual(windows["VUV_100-200nm"],
                               y["Ar2_singlet"] + y["Ar2_triplet"] + y["Ar_1s5_direct"] + y["CF4_D_to_X"], places=6)
        self.assertAlmostEqual(y["CF4_D_to_X"], 0.1 * y["CF4_plus"])
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "out.root"
            rootio.write(p, path)
            data = rootio.read(path)
        np.testing.assert_allclose(data["windows"]["yield"], p.windows()["yield"])
        values, _ = data["spectrum"]
        self.assertAlmostEqual(values.sum(), sum(y.values()), places=6)  # every shape inside 100-1200 nm
        self.assertEqual(data["meta"]["model"], "ArCF4/v1")


class OtherMixturesTests(unittest.TestCase):
    def test_all_models_load(self):
        self.assertEqual(available_models(), ["ArCF4/v1", "ArCO2/v1", "ArN2/v1", "HeCF4/v1"])

    def test_arn2_limits(self):
        files = series("ArN2", "uniform_70kVcm", "ArN2/v1")
        pure_ar = next(p for p in files if p.additive_pct == 0)
        pure_n2 = next(p for p in files if p.additive_pct == 100)
        self.assertEqual(pure_ar.yields["N2_2PS_direct"] + pure_ar.yields["N2_2PS_from_Ar"], 0)
        self.assertGreater(pure_ar.yields["Ar2_triplet"], 0)
        self.assertGreater(pure_n2.yields["N2_2PS_direct"], 0)
        self.assertEqual(pure_n2.yields["N2_2PS_from_Ar"] + pure_n2.yields["Ar2_singlet"] + pure_n2.yields["IR_750"], 0)

    def test_hecf4_has_no_argon_light(self):
        for p in series("HeCF4", "gem_1bar", "HeCF4/v1"):
            self.assertEqual(p.yields["VIS_ar"] + p.yields["Ar_3rd"], 0)
            self.assertGreater(p.yields["VIS_direct"], 0)

    def test_hecf4_equals_arcf4_equations(self):
        # Same equations and parameters: pure CF4 gives the same yields in both models.
        path = next((DATA / "HeCF4/secondary/gem_1bar").glob("cf4_100.0_*.root"))
        he, ar = predict(path, "HeCF4/v1").yields, predict(path, "ArCF4/v1").yields
        for key in he:
            self.assertAlmostEqual(he[key], ar[key], places=12)

    def test_arco2_stops_without_coefficients(self):
        path = next((DATA / "ArCO2/secondary").rglob("*.root"))
        with self.assertRaisesRegex(ValueError, "missing quenching coefficients for CO2"):
            predict(path, "ArCO2/v1")

    def test_undeclared_channel_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory) / "ArCF4" / "test"
            shutil.copytree(MODELS / "ArCF4/v1", folder)
            toml = folder / "model.toml"
            text = toml.read_text()
            start = text.index("[channels.CF4_D_to_X]")
            toml.write_text(text[:start] + text[text.index("\n\n", start) + 2:])
            model = Model(folder)
            with self.assertRaisesRegex(ValueError, "undeclared channel"):
                predict(next((DATA / "ArCF4/secondary/gem_1bar").glob("*.root")), model)

    def test_spectrum_is_exact_integral(self):
        p = predict(next((DATA / "ArCF4/secondary/thgem_1bar").glob("ar_90*.root")), "ArCF4/v1")
        fine = np.linspace(100, 1200, 220001)
        density = p.density(fine)
        binned = p.spectrum(SPECTRUM_EDGES)
        self.assertAlmostEqual(np.trapezoid(density, fine), binned.sum(), places=4)


if __name__ == "__main__":
    unittest.main()
