"""Valid-input regressions for antibody parsing and mutation proposals.

Predictor outputs and numbering are fixtures; these tests need no downloaded
weights and preserve the original proposal order and CDR handling.
"""

from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace
import tempfile
import unittest
from unittest.mock import patch

import pandas as pd

from node.antibody_node import AntibodyNode
from transition.biophi_mutation import AA20, BioPhiMutationTransition, _is_kabat_cdr


@dataclass(frozen=True)
class Position:
    label: str

    def format(self):
        return self.label


def score_table(sequence):
    scores = pd.DataFrame(0.01, index=range(len(sequence)), columns=list(AA20))
    for index, amino_acid in enumerate(sequence):
        scores.loc[index, amino_acid] = index / 1000
        scores.loc[index, "Y"] = 0.8
    return scores


class AntibodyInputTest(unittest.TestCase):
    def test_fasta_and_key_roundtrip(self):
        inline = ">VH\nacde\nfg\n>VL\nhikl\n"
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "pair.fa"
            path.write_text(inline)
            pair = AntibodyNode.node_from_key(path)
            self.assertEqual(pair.key(), "ACDEFG|HIKL")
            self.assertEqual(AntibodyNode.node_from_key(inline).key(), pair.key())
            self.assertEqual(AntibodyNode.node_from_key(pair.key()).key(), pair.key())
            self.assertEqual(AntibodyNode.unpack(pair.pack()).key(), pair.key())

    def test_state_discard_preserves_sequences(self):
        node = AntibodyNode("ACD", "EFG")
        node.discard_unneeded_states()
        self.assertEqual(node.key(), "ACD|EFG")


class MutationTest(unittest.TestCase):
    def setUp(self):
        self.node = AntibodyNode("ACDEFG", "HIKLMN")
        self.labels = {
            "H": ["H30", "H31", "H35A", "H36", "H50", "H66"],
            "L": ["L23", "L24", "L34A", "L35", "L50", "L57"],
        }

    def number(self, sequence, **kwargs):
        chain = "H" if sequence == self.node.heavy_seq else "L"
        return SimpleNamespace(positions=list(map(Position, self.labels[chain])))

    def test_framework_proposals_match_original_order_and_probabilities(self):
        with (
            patch("transition.biophi_mutation.AbChain", side_effect=self.number),
            patch(
                "transition.biophi_mutation.sapiens.predict_scores",
                side_effect=lambda seq, **kwargs: score_table(seq),
            ),
        ):
            children = BioPhiMutationTransition(top_k=2).next_nodes(self.node)
        self.assertEqual(
            [child.last_action for child in children],
            [("H", 0, "Y"), ("H", 3, "Y"), ("L", 0, "Y"), ("L", 3, "Y")],
        )
        self.assertAlmostEqual(sum(child.last_prob for child in children), 1.0)
        for child in children:
            self.assertIs(child.parent, self.node)
            self.assertEqual(sum(a != b for a, b in zip(child.key(), self.node.key())), 1)
            for index in (1, 2, 4):
                self.assertEqual(child.heavy_seq[index], self.node.heavy_seq[index])
                self.assertEqual(child.light_seq[index], self.node.light_seq[index])

    def test_heavy_only_proposals_leave_light_chain_unchanged(self):
        with (
            patch("transition.biophi_mutation.AbChain", side_effect=self.number),
            patch(
                "transition.biophi_mutation.sapiens.predict_scores",
                side_effect=lambda seq, **kwargs: score_table(seq),
            ),
        ):
            children = BioPhiMutationTransition(top_k=2, mutate_chains=("H",)).next_nodes(self.node)
        self.assertEqual(len(children), 2)
        self.assertTrue(all(child.light_seq == self.node.light_seq for child in children))
        self.assertEqual([child.last_prob for child in children], [0.5, 0.5])

    def test_kabat_boundaries_and_insertions(self):
        for label in (
            "H31",
            "H35A",
            "H50",
            "H65",
            "H95",
            "H102",
            "L24",
            "L34A",
            "K50",
            "L56",
            "L89",
            "L97",
        ):
            with self.subTest(label=label):
                self.assertTrue(_is_kabat_cdr(label))
        for label in (
            "H30",
            "H36",
            "H49",
            "H66",
            "H94",
            "H103",
            "L23",
            "L35",
            "L49",
            "L57",
            "L88",
            "L98",
        ):
            with self.subTest(label=label):
                self.assertFalse(_is_kabat_cdr(label))

    def test_cdr_switch_filters_before_top_k(self):
        with (
            patch("transition.biophi_mutation.AbChain", side_effect=self.number),
            patch("transition.biophi_mutation.sapiens.predict_scores",
                  side_effect=lambda seq, **kwargs: score_table(seq)),
        ):
            for enabled, positions in [(False, [0, 3, 5]), (True, [0, 1, 2])]:
                with self.subTest(allow_cdr_mutations=enabled):
                    transition = BioPhiMutationTransition(top_k=3, allow_cdr_mutations=enabled)
                    children = transition.next_nodes(self.node)
                    self.assertEqual(
                        [child.last_action for child in children],
                        [(chain, i, "Y") for chain in ("H", "L") for i in positions],
                    )
                    self.assertAlmostEqual(sum(child.last_prob for child in children), 1.0)

    def test_cdr_on_handles_partial_numbering_and_missing_scores(self):
        scores = score_table(self.node.heavy_seq)
        scores.loc[0, "A"] = float("nan")
        scores.loc[1, "Y"] = float("nan")
        positions = list(map(Position, self.labels["H"][:3]))
        with (
            patch("transition.biophi_mutation.AbChain", return_value=SimpleNamespace(positions=positions)),
            patch("transition.biophi_mutation.sapiens.predict_scores", return_value=scores),
        ):
            transition = BioPhiMutationTransition(mutate_chains=("H",), allow_cdr_mutations=True)
            actions = [child.last_action for child in transition.next_nodes(self.node)]
            self.assertEqual(actions, [("H", 1, "A"), ("H", 2, "Y")])

    def test_quoted_false_cannot_enable_mutations(self):
        with self.assertRaisesRegex(TypeError, "allow_cdr_mutations"):
            BioPhiMutationTransition(allow_cdr_mutations="false")


if __name__ == "__main__":
    unittest.main()
