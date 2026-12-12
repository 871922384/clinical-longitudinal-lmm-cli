"""SVG generator tests: validity, determinism, escaping, content."""

import unittest
import xml.etree.ElementTree as ET

from support import EXAMPLES

from clinical_lmm_cli.data import read_csv
from clinical_lmm_cli.icc import icc_from_rows
from clinical_lmm_cli.svg import icc_forest_svg, trajectory_svg

NS = "{http://www.w3.org/2000/svg}"


def _groups():
    return [
        {
            "name": "control",
            "points": [(0.0, 10.0, 9.0, 11.0, 12.0), (3.0, 10.5, 9.6, 11.4, 12.0),
                       (6.0, 11.0, 10.1, 11.9, 12.0)],
            "subjects": [("SYN-S1", [(0.0, 9.8), (3.0, 10.4), (6.0, 11.2)]),
                         ("SYN-S2", [(0.0, 10.4), (3.0, 10.9), (6.0, 10.7)])],
        },
        {
            "name": "intervention",
            "points": [(0.0, 10.2, 9.1, 11.3, 11.0), (3.0, 13.0, 12.0, 14.0, 11.0),
                       (6.0, 15.1, 14.0, 16.2, 11.0)],
            "subjects": [("SYN-S3", [(0.0, 10.0), (3.0, 12.9), (6.0, 15.0)])],
        },
    ]


class TrajectoryTests(unittest.TestCase):
    def test_valid_xml(self):
        text = trajectory_svg(_groups())
        root = ET.fromstring(text)
        self.assertEqual(root.tag, NS + "svg")

    def test_title_and_desc(self):
        text = trajectory_svg(_groups(), title="Synthetic trial")
        root = ET.fromstring(text)
        title = root.find(NS + "title")
        desc = root.find(NS + "desc")
        self.assertEqual(title.text, "Synthetic trial")
        self.assertIn("95% confidence", desc.text)

    def test_deterministic(self):
        self.assertEqual(trajectory_svg(_groups()), trajectory_svg(_groups()))

    def test_without_spaghetti(self):
        text = trajectory_svg(_groups(), spaghetti=False)
        self.assertNotIn("stroke-opacity=\"0.25\"", text)

    def test_with_spaghetti(self):
        text = trajectory_svg(_groups(), spaghetti=True)
        self.assertIn("stroke-opacity=\"0.25\"", text)

    def test_sample_size_labels(self):
        text = trajectory_svg(_groups())
        self.assertEqual(text.count("n=12"), 3)
        self.assertIn("n=11", text)

    def test_error_bars(self):
        text = trajectory_svg(_groups())
        root = ET.fromstring(text)
        lines = [el for el in root.iter(NS + "line") if el.get("stroke") == "#1f5fa8"]
        self.assertGreaterEqual(len(lines), 6)

    def test_escaping(self):
        groups = _groups()
        groups[0]["name"] = "a<b&c"
        root = ET.fromstring(trajectory_svg(groups))
        texts = [el.text for el in root.iter(NS + "text")]
        self.assertIn("a<b&c", texts)

    def test_no_nan(self):
        text = trajectory_svg(_groups())
        self.assertNotIn("nan", text.lower())
        self.assertNotIn("inf", text.lower())

    def test_axis_labels(self):
        root = ET.fromstring(trajectory_svg(_groups(), x_label="Month", y_label="Score"))
        texts = [el.text for el in root.iter(NS + "text")]
        self.assertIn("Month", texts)
        self.assertIn("Score", texts)

    def test_flat_data(self):
        groups = [{"name": "g", "points": [(0.0, 5.0, 5.0, 5.0, 10.0),
                                           (1.0, 5.0, 5.0, 5.0, 10.0)], "subjects": []}]
        root = ET.fromstring(trajectory_svg(groups))
        self.assertEqual(root.tag, NS + "svg")

    def test_single_timepoint(self):
        groups = [{"name": "g", "points": [(0.0, 5.0, 4.0, 6.0, 10.0)], "subjects": []}]
        root = ET.fromstring(trajectory_svg(groups))
        self.assertEqual(root.tag, NS + "svg")

    def test_empty_raises(self):
        with self.assertRaises(ValueError):
            trajectory_svg([])

    def test_dpi_independent_dimensions(self):
        root = ET.fromstring(trajectory_svg(_groups(), width=1000, height=600))
        self.assertEqual(root.get("width"), "1000")
        self.assertEqual(root.get("height"), "600")

    def test_subtitle(self):
        root = ET.fromstring(trajectory_svg(_groups(), subtitle="Synthetic demo only"))
        texts = [el.text for el in root.iter(NS + "text")]
        self.assertIn("Synthetic demo only", texts)

    def test_disclaimer_present(self):
        self.assertIn("Synthetic data (SYN-) only", trajectory_svg(_groups()))


class ICCForestTests(unittest.TestCase):
    def setUp(self):
        _, rows = read_csv(EXAMPLES / "cluster_cross_sectional_synthetic.csv")
        self.result = icc_from_rows(rows, "value", "cluster")
        self.clusters = [(c.cluster, c.mean, c.ci_low, c.ci_high, c.n)
                         for c in self.result.clusters]
        self.grand = sum(c.n * c.mean for c in self.result.clusters) / self.result.n_total

    def test_valid_xml(self):
        text = icc_forest_svg(self.clusters, self.grand, self.result.icc,
                              self.result.ci_low, self.result.ci_high,
                              self.result.design_effect_unequal, self.result.n_total)
        ET.fromstring(text)

    def test_deterministic(self):
        args = (self.clusters, self.grand, self.result.icc, self.result.ci_low,
                self.result.ci_high, self.result.design_effect_unequal, self.result.n_total)
        self.assertEqual(icc_forest_svg(*args), icc_forest_svg(*args))

    def test_summary_values(self):
        text = icc_forest_svg(self.clusters, self.grand, self.result.icc,
                              self.result.ci_low, self.result.ci_high,
                              self.result.design_effect_unequal, self.result.n_total)
        self.assertIn(f"{self.result.icc:.3f}", text)
        self.assertIn(f"{self.result.design_effect_unequal:.3f}", text)

    def test_all_cluster_labels(self):
        text = icc_forest_svg(self.clusters, self.grand, self.result.icc,
                              self.result.ci_low, self.result.ci_high,
                              self.result.design_effect_unequal, self.result.n_total)
        self.assertIn("SYN-K01", text)
        self.assertIn("SYN-K32", text)

    def test_height_scales(self):
        root = ET.fromstring(icc_forest_svg(self.clusters, self.grand, self.result.icc,
                                           self.result.ci_low, self.result.ci_high,
                                           self.result.design_effect_unequal,
                                           self.result.n_total))
        self.assertGreater(int(root.get("height")), 500)

    def test_empty_raises(self):
        with self.assertRaises(ValueError):
            icc_forest_svg([], 0.0, 0.1, 0.0, 0.2, 1.2, 10)

    def test_many_clusters_deterministic(self):
        clusters = [(f"c{i}", float(i), i - 0.5, i + 0.5, 10) for i in range(80)]
        a = icc_forest_svg(clusters, 40.0, 0.2, 0.1, 0.3, 1.5, 800)
        b = icc_forest_svg(clusters, 40.0, 0.2, 0.1, 0.3, 1.5, 800)
        self.assertEqual(a, b)


if __name__ == "__main__":
    unittest.main()
