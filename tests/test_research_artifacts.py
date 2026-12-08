import json
from pathlib import Path
import unittest

import numpy as np

from g1.fan import FanBeam, Geometry
from g2.common import CFG, sha
from g2.score import HOLE, MATERIAL, UNCERTAIN, classify, matching
from g3.replay import FREEZE_SHA
from g3.score import REQUIRED_SOURCES


ROOT = Path(__file__).resolve().parents[1]


class NumericalTests(unittest.TestCase):
    def test_fan_beam_discrete_adjoint(self):
        geometry = Geometry(410.66, 553.74, 0.2, 32, 13.0)
        operator = FanBeam(geometry, n=20)
        angles = [0.0, 23.0, 90.0, 145.0, 270.0]
        rng = np.random.default_rng(431)
        image = rng.normal(size=(20, 20))
        measurements = rng.normal(size=(len(angles), 32))
        projection_inner = np.vdot(operator.forward(image, angles), measurements)
        image_inner = np.vdot(image, operator.adjoint(measurements, angles))
        np.testing.assert_allclose(projection_inner, image_inner, rtol=1e-12, atol=1e-12)

    def test_matching_prefers_cardinality(self):
        # The highest-IoU pair would leave candidate 2 without a qualifying match.
        overlaps = np.array([[0.9, 0.3], [0.4, 0.19]])
        result = matching([1, 2], overlaps)
        self.assertEqual({(item["candidate"], item["hole"]) for item in result}, {(1, 2), (2, 1)})
        self.assertEqual(matching([], overlaps), [])

    def test_abstention_band_includes_both_boundaries(self):
        rule = {"threshold": 0.5, "halfwidth": 0.125}
        examples = [(0.25, MATERIAL), (0.375, UNCERTAIN), (0.625, UNCERTAIN), (0.75, HOLE)]
        for difference, expected in examples:
            with self.subTest(difference=difference):
                raw = {"fit": "ambiguous", "difference": difference}
                self.assertEqual(classify(raw, rule)[0], expected)


class DistributionTests(unittest.TestCase):
    def test_frozen_configuration_matches_sources_and_reference_thresholds(self):
        method = ROOT / "config/frozen-method.json"
        lock = json.loads((ROOT / "config/scoring-source-lock.json").read_text())
        record = json.loads(method.read_text())
        self.assertEqual(sha(method), FREEZE_SHA)
        self.assertEqual(lock["freeze_sha256"], FREEZE_SHA)
        self.assertGreaterEqual(set(lock["sources"]), REQUIRED_SOURCES)
        self.assertEqual(record["design"], CFG)
        published_thresholds = ROOT / "results/G3-001/evaluation/thresholds.json"
        self.assertEqual(record["parameters_all_five"], json.loads(published_thresholds.read_text()))
        groups = [record["selection_sources"], record["g1_implementation"], lock["sources"]]
        groups.append({f"g2/{name}": digest for name, digest in record["scoring_code_sha256"].items()})
        for group in groups:
            for path, expected in group.items():
                with self.subTest(path=path):
                    self.assertEqual(sha(ROOT / path), expected)

    def test_historical_holdout_tables_match_score_seal(self):
        result = ROOT / "results/G3-001"
        sealed = json.loads((result / "score-seal.json").read_text())
        self.assertEqual((sealed["references"], sealed["cases"]), (21, 2835))
        for path in sorted((result / "evaluation").iterdir()):
            with self.subTest(path=path.name):
                self.assertEqual(sha(path), sealed["evaluation"][path.name])


if __name__ == "__main__":
    unittest.main()
