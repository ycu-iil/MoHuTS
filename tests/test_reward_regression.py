"""Golden checks for the original MoHuTS reward calculations."""

from types import SimpleNamespace
import unittest
from unittest.mock import patch

from reward.humanness_tm_reward_01 import HumannessReward01, _aggrescan_na4vss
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
