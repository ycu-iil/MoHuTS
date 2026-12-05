"""Real ChemTSv3 1.0.0 API checks, without model inference.

Run from the repository root: python -m unittest tests.test_reward_integration -v
Requires the port's Python dependencies, but no external OASis DB or GPU.
"""

import copy
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from chemtsv3.generator import MCTS
from chemtsv3.utils import conf_from_yaml, generator_from_conf

from policy.research_uct import ResearchUCT
from reward.mohuts_reward import HumannessRewardOfficialOASis01
from tests.check_official_oasis import build_synthetic_db


ROOT = Path(__file__).resolve().parents[1]
WEIGHTS = dict(w_oasis=0.4, w_tm=0.2, w_cdr_rmsd=0.1, w_aggrescan=0.3)
COLUMNS = ["_oasis_01", "_tm_01", "_cdr_rmsd_01", "_aggrescan_na4vss_pair_01"]


class RewardIntegrationTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.db = Path(self.tmp.name) / "oasis.db"
        build_synthetic_db(self.db)
        self.conf = conf_from_yaml(ROOT / "config/humanize_pertuzumab_ab2_cdr_5gen.yaml")
        self.oasis_only = {key: float(key == "w_oasis") for key in WEIGHTS}

    def test_study_uct_draws_only_from_exact_maxima(self):
        policy = ResearchUCT(**self.conf["policy_args"])
        root = SimpleNamespace(n=4)
        root.children = [
            SimpleNamespace(parent=root, n=1, sum_r=r, best_r=r, last_prob=1.0)
            for r in (0.5, 0.5 - 5e-13, 0.5)
        ]
        first, _, last = root.children
        with patch("policy.research_uct.random.choices", return_value=[last]) as draw:
            self.assertIs(policy.select_child(root), last)
            draw.assert_called_once_with([first, last], weights=[1.0, 1.0], k=1)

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
        self.assertIsInstance(generator.policy, ResearchUCT)
        self.assertFalse(generator.avoid_duplicates)
        self.assertFalse(generator.transition.use_anarcii)
        self.assertFalse(generator.transition.allow_cdr_mutations)
        self.assertIsInstance(generator.reward, HumannessRewardOfficialOASis01)
        self.assertEqual(generator.n_eval_width, 1)
        values, reward = generator._eval(generator.root)
        self.assertEqual(generator.reward.objective_names(), COLUMNS)
        self.assertEqual(values, [0.8, 0.0, 0.0, 0.0])
        self.assertEqual(reward, 0.8)

    def test_four_objective_config_and_product(self):
        args = dict(self.conf["reward_args"], oasis_db=str(self.db))
        self.assertEqual({k: v for k, v in args.items() if k.startswith("w_")}, WEIGHTS)

        def reference(reward, **kwargs):
            reward._ab2_enable = True
            reward._start_mouse_cdr_atoms = {"H1": [1]}
            reward._start_mouse_fr_atom_map = {"H": 1}

        cls = HumannessRewardOfficialOASis01
        with (
            patch("reward.mohuts_reward.TmReward0to1") as tm,
            patch.object(cls, "_init_structure", reference),
            patch.object(cls, "_cdr_rmsd_01", lambda self, node: 0.9),
            patch.object(cls, "_aggrescan_na4vss_pair_01", lambda self, node: 0.6),
        ):
            tm.return_value.return_value = 0.7
            reward = cls(**args)
            node = SimpleNamespace(heavy_seq="AAAAAAAAAC", light_seq="CCCCCCCCCCC")
            values, total = reward.objective_values_and_reward(node)
            self.assertEqual(values, [0.8, 0.7, 0.9, 0.6])
            self.assertAlmostEqual(total, 0.8 ** 0.4 * 0.7 ** 0.2 * 0.9 ** 0.1 * 0.6 ** 0.3)
            self.assertEqual(reward(node), total)

    def test_four_columns_and_single_weight_replay(self):
        reward = HumannessRewardOfficialOASis01(oasis_db=str(self.db), **self.oasis_only)
        self.assertEqual(reward.objective_names(), COLUMNS)
        values = [0.2, 0.3, 0.4, 0.5]
        for index, active in enumerate(WEIGHTS):
            for weight in WEIGHTS:
                setattr(reward, weight, float(weight == active))
            self.assertEqual(reward.reward_from_objective_values(values), values[index])
        # Reject positional input from old ten-score files to avoid a silent column shift.
        with self.assertRaises(ValueError):
            reward.reward_from_objective_values([0.0] * 10)

    def test_requested_cdr_requires_initialized_reference(self):
        weights = dict(self.oasis_only, w_oasis=0.9, w_cdr_rmsd=0.1)
        with self.assertRaisesRegex(RuntimeError, "ABodyBuilder2/CDR-RMSD"):
            HumannessRewardOfficialOASis01(
                oasis_db=str(self.db), ab2_enable=False, **weights
            )

    def test_silent_weight_change_is_rejected(self):
        def failed_reference(reward, **kwargs):
            reward.w_cdr_rmsd = 0.0

        cls = HumannessRewardOfficialOASis01
        weights = dict(self.oasis_only, w_oasis=0.9, w_cdr_rmsd=0.1)
        with patch.object(cls, "_init_structure", failed_reference):
            with self.assertRaisesRegex(RuntimeError, "ABodyBuilder2/CDR-RMSD"):
                cls(oasis_db=str(self.db), **weights)


if __name__ == "__main__":
    unittest.main()
