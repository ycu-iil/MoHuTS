"""Golden checks for the original MoHuTS reward calculations."""

import math
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from reward.humanness_tm_reward_01 import HumannessReward01, _aggrescan_na4vss
from reward.cdr_rmsd import CDRStructureMixin
from reward.tm_reward import TmReward0to1


class RewardRegressionTest(unittest.TestCase):
    def test_aggregation_smoothing_matches_original_outputs(self):
        cases = (
            ("A", -91.51666666666668),
            ("ACDEFGHIKLMNPQRSTVWY", -11.292),
            ("A" * 75, -5.006666666666666),
            ("A" * 76, -5.087312030075188),
            ("A" * 175, -4.245918367346938),
            ("A" * 176, -4.2660353535353535),
            ("A" * 300, -3.9907407407407405),
            ("A" * 301, -3.998293566898218),
        )
        for sequence, expected in cases:
            with self.subTest(length=len(sequence)):
                self.assertAlmostEqual(_aggrescan_na4vss(sequence), expected, places=12)

    def test_parental_aggregation_score_is_half(self):
        reward = HumannessReward01(
            oasis_db="",
            w_sapiens=0.0,
            w_tm=0.0,
            w_cdr_rmsd=0.0,
            w_aggrescan=1.0,
            start_mouse_vh="A" * 110,
            start_mouse_vl="C" * 100,
        )
        node = SimpleNamespace(heavy_seq="A" * 110, light_seq="C" * 100)
        self.assertEqual(reward._aggrescan_na4vss_pair_01(node), 0.5)

    def test_mean_loop_rmsd_after_joint_framework_alignment(self):
        # H1 has two residues and L1 has one. Only L1 moves after alignment.
        # Equal weighting of the two loops gives d = (0 + 3) / 2 = 1.5 Å.
        class Prediction:
            def __init__(self, moved):
                self.moved = moved
                self.saves = 0

            def save(self, filename):
                self.saves += 1
                records = []
                sites = [
                    ("H", 1, 0, 0), ("H", 2, 1, 0), ("L", 1, 0, 1),
                    ("H", 27, 2, 2), ("H", 28, 3, 2), ("L", 27, 2, 3),
                ]
                for serial, (chain, number, x, y) in enumerate(sites, 1):
                    z = 3 if self.moved and (chain, number) == ("L", 27) else 0
                    x += 5 if self.moved else 0
                    records.append(
                        f"ATOM  {serial:5d}  CA  ALA {chain}{number:4d}    "
                        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C\n"
                    )
                Path(filename).write_text("".join(records) + "END\n")

        parent, candidate = Prediction(False), Prediction(True)
        predictor = SimpleNamespace(predict=lambda pair: parent if pair["H"] == "AAA" else candidate)
        fake_module = SimpleNamespace(ABodyBuilder2=lambda **kwargs: predictor)
        node = SimpleNamespace(heavy_seq="ACA", light_seq="AAA")
        score = CDRStructureMixin()
        score.w_cdr_rmsd = 0.1
        with tempfile.TemporaryDirectory() as directory, patch.dict(sys.modules, ImmuneBuilder=fake_module):
            score._init_structure(True, False, "imgt", directory, "AAA", "AAA", 5.0)
            self.assertAlmostEqual(score._cdr_rmsd_01(node), (1 + math.exp(-3)) / 2, places=12)
        self.assertEqual((parent.saves, candidate.saves), (2, 2))

    def test_tm_calibration_midpoint_is_half(self):
        import numpy as np

        reward = TmReward0to1.__new__(TmReward0to1)
        reward.model = SimpleNamespace(predict=lambda embedding: [reward._mu])
        node = SimpleNamespace(heavy_seq="A" * 110, light_seq="C" * 100)
        with patch("reward.tm_reward._get_ablang2_embedding", return_value=np.zeros(2)):
            self.assertEqual(reward(node), 0.5)
        self.assertEqual(node.extra_info["predicted_tm"], reward._mu)


if __name__ == "__main__":
    unittest.main()
