"""Check the distributed examples without a model download or external database."""

from pathlib import Path
import unittest

from chemtsv3.utils import conf_from_yaml

from node.antibody_node import AntibodyNode


ROOT = Path(__file__).resolve().parents[1]
FIRST_SEEDS = {
    "certolizumab": 1777652079,
    "pertuzumab": 1778352755,
    "bevacizumab": 1778308048,
    "omalizumab": 1778306206,
    "eculizumab": 1778388286,
}


class StudyConfigTest(unittest.TestCase):
    def test_examples_differ_only_by_input_output_seed_and_budget(self):
        example = conf_from_yaml(ROOT / "config/humanize_pertuzumab_ab2_cdr_5gen.yaml")
        self.assertEqual(example["max_generations"], 5)
        self.assertNotIn("seed", example)
        self.assertFalse(example["transition_args"]["allow_cdr_mutations"])
        self.assertFalse(example["transition_args"]["use_anarcii"])
        self.assertEqual(example["transition_args"]["mutate_chains"], ["H", "L"])
        self.assertEqual(example["transition_args"]["top_k"], 16)
        self.assertEqual(example["policy_args"], {"best_rate": 0.5, "c": 0.01})
        self.assertEqual(example["reward_args"]["parent_fasta"], example["root"])
        self.assertFalse({"start_mouse_vh", "start_mouse_vl"} & example["reward_args"].keys())

        parents = set()
        paths = {p.stem: p for p in (ROOT / "config/study").glob("*.yaml")}
        self.assertEqual(paths.keys(), FIRST_SEEDS.keys())
        for case, seed in FIRST_SEEDS.items():
            with self.subTest(case=case):
                cfg = conf_from_yaml(paths[case])
                fasta = f"sandbox/start_parental_{case}.fa"
                parents.add(AntibodyNode.node_from_key(ROOT / fasta).key())
                expected = dict(
                    example,
                    root=fasta,
                    seed=seed,
                    max_generations=3000,
                    output_dir=f"generation_results/study/{case}",
                    reward_args=dict(
                        example["reward_args"],
                        parent_fasta=fasta,
                        ab2_out_dir=f"sandbox/ab2_study_{case}",
                    ),
                )
                self.assertEqual(cfg, expected)
        self.assertEqual(len(parents), len(FIRST_SEEDS))

    def test_reject_ambiguous_parent_input(self):
        for fasta in (
            ">VH\nAAAA\n>VL\n",
            ">VH\n>VL\nAAAA\n>extra\nCCCC\n",
            ">VH\nAAAA\n>VL\nCCCC\n>extra\nEEEE\n",
            ">VH\nAAAA\n",
        ):
            with self.subTest(fasta=fasta), self.assertRaises(ValueError):
                AntibodyNode.node_from_key(fasta)
