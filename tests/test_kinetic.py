from pathlib import Path
import tempfile
import unittest

import numpy as np
import pandas as pd

from kinetic import rootio
from kinetic.model import POPULATIONS, KineticModel, evaluate, load_series
from kinetic.paths import DATA, FIT_REPOSITORY

SECONDARY = DATA / "ArCF4" / "secondary"
REFERENCE = FIT_REPOSITORY / "data/processed/secondary/ArCF4_paper/gem_1bar/populations/ArCF4_secondary.csv"


class KineticModelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        series = load_series(SECONDARY)
        cls.gem_1bar = series[(series.detector == "gem") & (series.pressure_label == "1bar")]
        cls.model = KineticModel()

    @unittest.skipUnless(REFERENCE.exists(), "ScintillationModel_RareGasMixtures not available")
    def test_populations_match_reference_table(self):
        ref = pd.read_csv(REFERENCE).set_index("file").reindex(self.gem_1bar.file)
        mine = self.gem_1bar.set_index("file")
        for column in POPULATIONS + ["ne"]:
            np.testing.assert_allclose(mine[column], ref[column], err_msg=column)

    def test_yields_match_guide_ocw_optimum(self):
        # GEM 1 bar, gap 0.05 mm: (UV 200-400, VIS, IR) from the reference cache
        expected = {0.01: (0.033666, 0.134442, 0.124762),
                    0.05: (0.083487, 0.332142, 0.060295),
                    0.20: (0.103235, 0.404144, 0.025778)}
        for f, (uv, vis, ir) in expected.items():
            y = evaluate(self.model, self.gem_1bar, f)
            self.assertAlmostEqual(y["UV"], uv, places=6)
            self.assertAlmostEqual(y["VIS"], vis, places=6)
            self.assertAlmostEqual(y["IR"], ir, places=6)

    def test_single_file_equals_series_node(self):
        for _, row in self.gem_1bar.iterrows():
            single, node = self.model.predict(row), evaluate(self.model, self.gem_1bar, row.f)
            for key in ("UV", "VIS", "IR"):
                self.assertAlmostEqual(single[key], node[key], places=12)

    def test_root_layout(self):
        row = self.gem_1bar.iloc[5]
        yields = self.model.predict(row)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "out.root"
            rootio.write(row, yields, path)
            data = rootio.read(path)
        windows = data["windows"].set_index("name")["yield"]
        self.assertAlmostEqual(windows["UV_200-400nm"], yields["UV"])
        self.assertAlmostEqual(windows["VIS_400-800nm"], yields["VIS"] + yields["IR"])
        self.assertAlmostEqual(windows["IR_lines"], yields["IR"])
        values, edges = data["spectrum"]
        self.assertAlmostEqual(values.sum(), yields["UV"] + yields["VIS"] + yields["IR"], places=4)
        self.assertEqual(data["meta"]["unit"], "photons/electron")


if __name__ == "__main__":
    unittest.main()
