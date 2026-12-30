"""Sapiens proposals for the tree search described in Methods §2.3."""

from chemtsv3.transition import Transition
from node.antibody_node import AntibodyNode
import sapiens
import pandas as pd
import re
from typing import Optional
from abnumber.chain import Chain as AbChain

AA20 = "ACDEFGHIKLMNPQRSTVWY"


def _imgt_major(label) -> Optional[int]:
    """Return the numeric portion of a position label, ignoring insertion suffixes."""
    m = re.search(r"(\d+)", str(label))
    return int(m.group(1)) if m else None


def _is_kabat_cdr(label) -> bool:
    """Identify Kabat CDR positions for heavy and light chains, including insertions."""
    if label is None:
        return False
    n = _imgt_major(label)
    if n is None:
        return False

    s = str(label)
    chain = s[0].upper() if s else ""

    if chain == "H":
        return (31 <= n <= 35) or (50 <= n <= 65) or (95 <= n <= 102)
    else:
        return (24 <= n <= 34) or (50 <= n <= 56) or (89 <= n <= 97)


class SapiensMutationTransition(Transition):
    """Propose single substitutions on the chains selected by mutate_chains."""

    def __init__(
        self,
        top_k: int = 5,
        mutate_chains: tuple[str, ...] = ("H", "L"),
        logger=None,
        use_anarcii: bool = True,
        allow_cdr_mutations: bool = False,
    ) -> None:
        if not isinstance(allow_cdr_mutations, bool):
            raise TypeError("allow_cdr_mutations must be a YAML boolean (true or false)")
        self.allow_cdr_mutations = allow_cdr_mutations
        self.top_k = top_k
        self.use_anarcii = use_anarcii

        self.mutate_chains = tuple(mutate_chains)
        super().__init__(logger=logger)

    def next_nodes(self, node: AntibodyNode):
        """Return child nodes with normalized transition probabilities."""
        transitions = self.transitions_with_probs(node)
        children = []
        for action, child, prob in transitions:
            child.last_action = action
            child.last_prob = float(prob)
            children.append(child)
        total = sum(c.last_prob for c in children)
        if total > 0:
            for c in children:
                c.last_prob /= total
        return children

    def transitions_with_probs(self, node: AntibodyNode):
        """Return (action, child, probability) tuples in the configured chain order."""
        cands = []

        for chain in self.mutate_chains:
            seq = node.heavy_seq if chain == "H" else node.light_seq
            seqlen = len(seq)

            print(f"[DEBUG sapiens_mutation] chain={chain}, seqlen={seqlen}")

            scores = sapiens.predict_scores(seq=seq, chain_type=chain)
            if not isinstance(scores, pd.DataFrame):
                scores = pd.DataFrame(scores)

            print(
                "[DEBUG sapiens_mutation] "
                f"chain={chain}, scores shape={scores.shape}, "
                f"columns={list(scores.columns)}"
            )

            available_cols = [aa for aa in AA20 if aa in scores.columns]
            if not available_cols:
                print(
                    f"[DEBUG sapiens_mutation] chain={chain}: "
                    "no available AA20 columns in scores, skip this chain"
                )
                continue

            # Number the current chain at expansion, as in the study. The
            # parent-position CDR check on saved results is a separate audit.
            try:
                positions = list(
                    AbChain(
                        sequence=seq,
                        scheme="kabat",
                        cdr_definition="kabat",
                        use_anarcii=self.use_anarcii,
                    ).positions
                )

                debug_labels = []
                for i, pos in enumerate(positions[:10]):
                    debug_labels.append((i, pos.format() if pos is not None else None))
                print(
                    f"[DEBUG sapiens_mutation] chain={chain} "
                    f"first positions (index, Kabat): {debug_labels}"
                )
            except Exception as e:
                print(f"[DEBUG sapiens_mutation] chain={chain}: AbChain alignment failed: {e}")
                # Historical fallback: no CDR mask on this chain if alignment fails.
                positions = [None] * seqlen

            L = min(seqlen, len(scores))
            # The archived Kabat CDR-ON version also clipped partial alignments
            # and ignored missing scores. Keep those checks specific to ON.
            if self.allow_cdr_mutations:
                L = min(L, len(positions))
            print(f"[DEBUG sapiens_mutation] chain={chain} effective length L={L}")

            cur_scores = []
            cur_index = []

            for p in range(L):
                label = positions[p].format() if positions[p] is not None else None
                # Apply the study mask before ranking eligible positions.
                if not self.allow_cdr_mutations and _is_kabat_cdr(label):
                    continue

                cur_aa = seq[p]
                if cur_aa not in scores.columns:
                    continue

                current = scores.iloc[p][cur_aa]
                if self.allow_cdr_mutations and pd.isna(current):
                    continue
                cur_scores.append(float(current))
                cur_index.append(p)

            if not cur_index:
                print(
                    f"[DEBUG sapiens_mutation] chain={chain}: "
                    "no eligible positions for mutation after score filtering"
                )
                continue

            debug_pos_info = []
            for idx, score in list(zip(cur_index, cur_scores))[:10]:
                label = positions[idx].format() if positions[idx] is not None else None
                debug_pos_info.append((idx, label, score))
            print(
                f"[DEBUG sapiens_mutation] chain={chain} "
                f"first eligible positions (idx, Kabat, cur_score): {debug_pos_info}"
            )

            cur_series = pd.Series(cur_scores, index=cur_index)

            # Rank positions by the current residue's score within each chain.
            low_idx = cur_series.sort_values().head(self.top_k).index

            debug_low = []
            for idx in low_idx:
                label = positions[idx].format() if positions[idx] is not None else None
                debug_low.append((idx, label, float(cur_series.loc[idx])))
            print(
                f"[DEBUG sapiens_mutation] chain={chain} "
                f"selected low-score positions (idx, Kabat, cur_score): {list(debug_low)}"
            )

            for p in low_idx:
                if not (0 <= p < L):
                    print(f"[DEBUG sapiens_mutation] chain={chain} idx={p}: out of range, skip")
                    continue

                label = positions[p].format() if positions[p] is not None else None
                row = scores.iloc[p][available_cols]
                if self.allow_cdr_mutations:
                    row = pd.to_numeric(row, errors="coerce").dropna()
                cur_aa = seq[p]
                if cur_aa in row.index:
                    row = row.drop(cur_aa)
                if row.empty:
                    print(
                        f"[DEBUG sapiens_mutation] chain={chain} idx={p} Kabat={label}: "
                        "row empty after dropping current AA, skip"
                    )
                    continue

                # The current residue was removed above, so each child differs
                # from its parent at exactly one position.
                best_aa = row.idxmax()

                sorted_row = row.sort_values(ascending=False)
                debug_row = sorted_row.head(5)
                print(
                    f"[DEBUG sapiens_mutation] chain={chain} idx={p} Kabat={label} "
                    f"cur_aa={cur_aa} -> best_aa={best_aa}"
                )
                print(
                    f"[DEBUG sapiens_mutation] chain={chain} idx={p} Kabat={label} "
                    f"AA score top5 (AA: score): {dict(debug_row)}"
                )

                if chain == "H":
                    new_h = seq[:p] + best_aa + seq[p + 1 :]
                    new_l = node.light_seq
                else:
                    new_h = node.heavy_seq
                    new_l = seq[:p] + best_aa + seq[p + 1 :]

                start = max(p - 3, 0)
                end = min(p + 4, seqlen)
                orig_context = seq[start:end]
                if chain == "H":
                    new_seq_context = new_h[start:end]
                else:
                    new_seq_context = new_l[start:end]
                print(
                    f"[DEBUG sapiens_mutation] chain={chain} idx={p} Kabat={label} "
                    f"context '{orig_context}' -> '{new_seq_context}'"
                )

                new_node = AntibodyNode(new_h, new_l, parent=node, last_action=(chain, p, best_aa))

                cands.append(((chain, p, best_aa), new_node, 1.0))

        # Sapiens determines the candidate set. The search samples uniformly
        # from the combined list of proposed children across selected chains.
        p = 1 / len(cands) if cands else 1.0

        print(f"[DEBUG sapiens_mutation] total_candidates={len(cands)}, assigned_prob={p}")

        return [(a, n, p) for a, n, _ in cands]
