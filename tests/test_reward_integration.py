"""Real ChemTSv3 1.0.0 API checks, without model inference.

Run from the repository root: python -m unittest tests.test_reward_integration -v
Requires the port's Python dependencies, but no external OASis DB or GPU.
"""

import copy
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from chemtsv3.generator import MCTS
from chemtsv3.policy import UCT
from chemtsv3.utils import conf_from_yaml, generator_from_conf

from reward.humanness_tm_reward_01 import HumannessReward01
from reward.official_oasis_reward import HumannessRewardOfficialOASis01
from tests.check_official_oasis import build_synthetic_db


ROOT = Path(__file__).resolve().parents[1]
WEIGHTS = dict(
    w_sapiens=0.0, w_oasis=0.4, w_humatch=0.0, w_tm=0.2,
    w_cdr_rmsd=0.1, w_tap=0.0, w_lap=0.0, w_mhc=0.0,
    w_rosetta=0.0, w_aggrescan=0.3,
)


class RewardIntegrationTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.db = Path(self.tmp.name) / "oasis.db"
        build_synthetic_db(self.db)
        self.conf = conf_from_yaml(ROOT / "config/humanize_pertuzumab_ab2_cdr_5gen.yaml")
        self.oasis_only = {key: float(key == "w_oasis") for key in WEIGHTS}

    def test_v3_loads_and_evaluates_official_reward(self):
        # Keep the shipped class names and API settings, with OASis as the
        # only enabled objective so learned model weights are unnecessary.
        conf = copy.deepcopy(self.conf)
        conf["output_dir"] = str(Path(self.tmp.name) / "v3")
        conf["root"] = "AAAAAAAAAC|CCCCCCCCCCC"
        conf["seed"] = 1
        conf["reward_args"].update(self.oasis_only)
        conf["reward_args"].update(oasis_db=str(self.db), ab2_enable=False)
        generator = generator_from_conf(conf, base_dir=str(ROOT))
        self.assertIsInstance(generator, MCTS)
        self.assertIsInstance(generator.policy, UCT)
        self.assertIsInstance(generator.reward, HumannessRewardOfficialOASis01)
        self.assertEqual(generator.n_eval_width, 1)
        with patch.object(generator.reward._bio_phi, "_oasis_percentile",
                          side_effect=AssertionError("Legacy OASis was called")):
            values, reward = generator._eval(generator.root)
        self.assertEqual(values[1], 0.8)
        self.assertEqual(reward, 0.8)

    def test_current_weights_keep_geometric_aggregation(self):
        for name, value in WEIGHTS.items():
            self.assertEqual(self.conf["reward_args"][name], value)
        reward = HumannessRewardOfficialOASis01(
            oasis_db=str(self.db), ab2_enable=False, **self.oasis_only
        )
        # Check aggregation separately from the expensive predictors.
        for name, value in WEIGHTS.items():
            setattr(reward, name, value)
        result = reward.reward_from_objective_values(
            [0.0, 0.8, 0.0, 0.7, 0.9, 0.0, 0.0, 0.0, 0.0, 0.6]
        )
        self.assertAlmostEqual(result, 0.8 ** 0.4 * 0.7 ** 0.2 * 0.9 ** 0.1 * 0.6 ** 0.3)

    def test_saved_csv_column_order_and_single_weight_replay(self):
        # Archived CSVs include six optional scores even in four-objective runs.
        columns = [
            ("w_sapiens", "_sapiens_01"),
            ("w_oasis", "_oasis_01"),
            ("w_humatch", "_humatch_hl_01"),
            ("w_tm", "_tm_01"),
            ("w_cdr_rmsd", "_cdr_rmsd_01"),
            ("w_tap", "_tap_01"),
            ("w_lap", "_lap_01"),
            ("w_mhc", "_mhc_01"),
            ("w_rosetta", "_rosetta_01"),
            ("w_aggrescan", "_aggrescan_na4vss_pair_01"),
        ]
        reward = HumannessRewardOfficialOASis01(
            oasis_db=str(self.db), ab2_enable=False, **self.oasis_only
        )
        names = [name for _, name in columns]
        self.assertEqual(reward.objective_names(), names[:-1])
        values = [(index + 1) / 16 for index in range(len(columns))]
        for index, (active_weight, _) in enumerate(columns):
            with self.subTest(weight=active_weight):
                for weight, _ in columns:
                    setattr(reward, weight, float(weight == active_weight))
                self.assertEqual(reward.reward_from_objective_values(values), values[index])

        self.assertEqual(reward.objective_names(), names)
        self.assertEqual(reward.reward_from_objective_values(values[:-1]), 0.0)
        self.assertEqual(reward.reward_from_objective_values(values + [0.99]), values[-1])

    def test_requested_cdr_requires_initialized_reference(self):
        weights = dict(self.oasis_only, w_oasis=0.9, w_cdr_rmsd=0.1)
        with self.assertRaisesRegex(RuntimeError, "ABodyBuilder2/CDR-RMSD"):
            HumannessRewardOfficialOASis01(
                oasis_db=str(self.db), ab2_enable=False, **weights
            )

    def test_silent_weight_change_is_rejected(self):
        def failed_helper(reward, **kwargs):
            for name, value in self.oasis_only.items():
                setattr(reward, name, value)
            reward.w_oasis = 0.0

        with patch.object(HumannessReward01, "__init__", failed_helper):
            with self.assertRaisesRegex(RuntimeError, "changed configured weights"):
                HumannessRewardOfficialOASis01(oasis_db=str(self.db), **self.oasis_only)


if __name__ == "__main__":
    unittest.main()
