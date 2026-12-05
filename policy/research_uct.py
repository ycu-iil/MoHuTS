"""UCT child selection used in the archived MoHuTS searches."""

import random

from chemtsv3.node import Node
from chemtsv3.policy import UCT


class ResearchUCT(UCT):
    """Keep the study's exact ties and child order when descending the tree."""

    def select_child(self, node: Node) -> Node:
        scores = [self.score(child) for child in node.children]
        maximum = max(scores)
        tied = [child for child, score in zip(node.children, scores) if score == maximum]
        # The study consumed a random draw even for a unique maximum.
        return random.choices(tied, weights=[child.last_prob for child in tied], k=1)[0]
