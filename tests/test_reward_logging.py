"""Keep ChemTSv3 logging intact when importing ImmuneBuilder."""

import builtins
import logging
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from reward.humanness_tm_reward_01 import HumannessReward01


class RewardLoggingTest(unittest.TestCase):
    def setUp(self):
        self.addCleanup(logging.disable, logging.root.manager.disable)
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)

    def make_reward(self):
        return HumannessReward01(
            oasis_db="",
            w_sapiens=1.0,
            w_tm=0.0,
            w_cdr_rmsd=0.0,
            ab2_enable=True,
            ab2_out_dir=self.directory.name,
        )

    def test_import_restores_previous_logging_threshold(self):
        original_import = builtins.__import__
        for previous_threshold in (logging.NOTSET, logging.WARNING):
            with self.subTest(previous_threshold=previous_threshold):
                logging.disable(previous_threshold)
                constructor_thresholds = []

                def model_factory(**kwargs):
                    constructor_thresholds.append(logging.root.manager.disable)
                    return SimpleNamespace()

                def import_with_side_effect(name, *args, **kwargs):
                    if name == "ImmuneBuilder":
                        logging.disable()
                        return SimpleNamespace(ABodyBuilder2=model_factory)
                    return original_import(name, *args, **kwargs)

                with patch("builtins.__import__", side_effect=import_with_side_effect):
                    reward = self.make_reward()
                self.assertTrue(reward._ab2_enable)
                self.assertEqual(constructor_thresholds, [previous_threshold])
                self.assertEqual(logging.root.manager.disable, previous_threshold)

    def test_failed_import_restores_previous_logging_threshold(self):
        original_import = builtins.__import__
        logging.disable(logging.ERROR)

        def failed_import(name, *args, **kwargs):
            if name == "ImmuneBuilder":
                logging.disable()
                raise ImportError("Simulated ImmuneBuilder import failure")
            return original_import(name, *args, **kwargs)

        with patch("builtins.__import__", side_effect=failed_import):
            reward = self.make_reward()
        self.assertFalse(reward._ab2_enable)
        self.assertEqual(logging.root.manager.disable, logging.ERROR)


if __name__ == "__main__":
    unittest.main()
