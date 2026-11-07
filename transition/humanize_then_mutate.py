"""Optionally humanize the root pair, restore parental Kabat CDRs, then mutate.

With humanize_enable=False, use single-residue proposals from the first step.
The optional initial humanization requires the BioPhi CLI and an OASis database."""

import subprocess, tempfile, os, inspect
from typing import Any, List, Tuple

from transition.biophi_mutation import BioPhiMutationTransition
from chemtsv3.node import Node
from abnumber.chain import Chain as AbChain

OASIS_DB = os.getenv("OASIS_DB_PATH", "/data/yoshimura/project/OASis/OASis_9mers_v1.db")

_HUMANIZE_CACHE: dict[tuple[str, str], tuple[str, str]] = {}


def _read_two_chains(fa_path: str) -> tuple[str, str]:
    """Read the VH and VL records from BioPhi's humanized.fa output."""
    vh, vl, dest = [], [], None
    with open(fa_path) as f:
        for line in f:
            if line.startswith(">"):
                dest = vh if "VH" in line.upper() else vl
            else:
                if dest is not None:
                    dest.append(line.strip())
    return ("".join(vh), "".join(vl))


def _is_kabat_cdr_label(label: str) -> bool:
    """Identify Kabat CDR positions, treating Kappa labels as light-chain labels."""
    if not label:
        return False

    chain = label[0].upper()
    num_part = "".join(ch for ch in label[1:] if ch.isdigit())
    if not num_part:
        return False
    try:
        pos = int(num_part)
    except ValueError:
        return False

    if chain == "H":
        return (31 <= pos <= 35) or (50 <= pos <= 65) or (95 <= pos <= 102)
    elif chain in ("L", "K"):
        return (24 <= pos <= 34) or (50 <= pos <= 56) or (89 <= pos <= 97)
    return False


def _restore_kabat_cdr(orig_seq: str, hum_seq: str) -> str:
    """Restore parental residues at Kabat CDR sequence indices after humanization."""
    try:
        try:
            chain = AbChain(
                sequence=orig_seq,
                scheme="kabat",
                cdr_definition="kabat",
                use_anarcii=True,
            )
        except TypeError:
            chain = AbChain(sequence=orig_seq, scheme="kabat", use_anarcii=True)

        positions = list(chain.positions)
    except Exception as e:
        print("[DEBUG Humanize] Kabat alignment failed in _restore_kabat_cdr:", e)
        return hum_seq

    hum_list = list(hum_seq)
    L = min(len(orig_seq), len(hum_seq), len(positions))
    for i in range(L):
        pos = positions[i]
        if pos is None:
            continue
        label = pos.format()
        if _is_kabat_cdr_label(label):
            hum_list[i] = orig_seq[i]
    return "".join(hum_list)


def _attach_siblings(
    transitions: List[Tuple[Any, Node, float]],
) -> List[Tuple[Any, Node, float]]:
    """Attach the distinct child keys to every child for sibling-aware rewards."""
    siblings_keys: List[str] = []
    seen = set()
    for _, child, _ in transitions:
        try:
            k = child.key()
        except Exception:
            continue
        if k not in seen:
            siblings_keys.append(k)
            seen.add(k)

    if not siblings_keys:
        return transitions

    for _, child, _ in transitions:
        try:
            setattr(child, "siblings", siblings_keys)
        except Exception:
            pass

    return transitions


class HumanizeThenMutate(BioPhiMutationTransition):
    def __init__(self, *a, **kw):
        # YAML: transition_args: { humanize_enable: false }
        self.humanize_enable = bool(kw.pop("humanize_enable", True))

        env_disable = os.getenv("MOLGEN_DISABLE_HUMANIZE", "").strip().lower()
        if env_disable in ("1", "true", "yes", "on"):
            self.humanize_enable = False

        sig = inspect.signature(BioPhiMutationTransition.__init__).parameters
        super().__init__(*a, **{k: v for k, v in kw.items() if k in sig})

        self._humanized_initial_keys: set[str] = set()

    @staticmethod
    def _is_initial_antibody_node(node: Node) -> bool:
        parent = node.parent
        return parent is None or parent.__class__.__name__ == "SurrogateNode"

    @staticmethod
    def _humanize_cli(vh: str, vl: str) -> tuple[str, str]:
        """Run the BioPhi Sapiens CLI and return the humanized VH/VL pair."""
        key = (vh, vl)
        if key in _HUMANIZE_CACHE:
            return _HUMANIZE_CACHE[key]

        fasta = f">VH\n{vh}\n>VL\n{vl}\n"

        with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as fp_in:
            fp_in.write(fasta)
            in_path = fp_in.name

        with tempfile.TemporaryDirectory() as out_dir:
            subprocess.run(
                [
                    "biophi",
                    "sapiens",
                    in_path,
                    "--oasis-db",
                    OASIS_DB,
                    "--output",
                    out_dir,
                ],
                check=True,
            )
            hv, lv = _read_two_chains(os.path.join(out_dir, "humanized.fa"))

        os.unlink(in_path)
        _HUMANIZE_CACHE[key] = (hv, lv)
        return hv, lv

    def transitions_with_probs(self, node: Node) -> List[Tuple[Any, Node, float]]:
        node_key = node.key()
        if self._is_initial_antibody_node(node) and node_key not in self._humanized_initial_keys:
            self._humanized_initial_keys.add(node_key)

            if not self.humanize_enable:
                return _attach_siblings(super().transitions_with_probs(node))

            print("[DEBUG Humanize] input heavy:", node.heavy_seq[:50])
            print("[DEBUG Humanize] input light:", node.light_seq[:50])

            hv, lv = self._humanize_cli(node.heavy_seq, node.light_seq)

            hv = _restore_kabat_cdr(node.heavy_seq, hv)
            lv = _restore_kabat_cdr(node.light_seq, lv)

            print("[DEBUG Humanize] sapiens VH (CDR restored):", hv[:50])
            print("[DEBUG Humanize] sapiens VL (CDR restored):", lv[:50])

            new_node = node.__class__(hv, lv, parent=node, last_action="humanize", last_prob=1.0)
            return _attach_siblings([("humanize", new_node, 1.0)])

        return _attach_siblings(super().transitions_with_probs(node))
