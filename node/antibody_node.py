# node/antibody_node.py
from __future__ import annotations

import os
from pathlib import Path
from typing import Any, Optional, List

from chemtsv3.node import Node


def _read_fasta_records(path_or_text: str | os.PathLike) -> list[str]:
    """Read FASTA records from a file path or FASTA-formatted text."""
    if isinstance(path_or_text, os.PathLike) or os.path.exists(str(path_or_text)):
        text = Path(path_or_text).read_text()
    else:
        text = str(path_or_text)

    records: list[str] = []
    cur: list[str] = []
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur:
                records.append("".join(cur).upper())
                cur = []
            continue
        cur.append(line)
    if cur:
        records.append("".join(cur).upper())
    return records


class AntibodyNode(Node):
    """Node with heavy/light antibody chains.

    key(): ``VH|VL``.
    ``node_from_key`` also accepts a FASTA file path containing two records
    (VH then VL), so YAML can specify ``root: sandbox/start_parental_xxx.fa``.
    """

    def __init__(
        self,
        heavy_seq: str,
        light_seq: str,
        parent: Node | None = None,
        last_action: Any = None,
        last_prob: float = 1.0,
    ) -> None:
        self.heavy_seq = (heavy_seq or "").upper()
        self.light_seq = (light_seq or "").upper()
        self.siblings: Optional[List[str]] = None
        super().__init__(parent=parent, last_action=last_action, last_prob=last_prob)

    def key(self) -> str:
        return f"{self.heavy_seq}|{self.light_seq}"

    @classmethod
    def node_from_key(
        cls,
        key: str | os.PathLike,
        parent: Node | None = None,
        last_prob: float = 1.0,
        last_action: Any = None,
    ) -> "AntibodyNode":
        # Empty root, for YAML compatibility.
        if key is None or str(key) == "":
            vh, vl = "", ""
        # Preferred local usage: root: sandbox/start_parental_pertuzumab.fa
        elif isinstance(key, os.PathLike) or os.path.exists(str(key)):
            records = _read_fasta_records(key)
            if len(records) < 2:
                raise ValueError(f"Antibody FASTA root must contain at least 2 records (VH, VL): {key}")
            vh, vl = records[0], records[1]
        # Also allow inline FASTA text in YAML if desired.
        elif str(key).lstrip().startswith(">"):
            records = _read_fasta_records(str(key))
            if len(records) < 2:
                raise ValueError("Inline FASTA root must contain at least 2 records (VH, VL).")
            vh, vl = records[0], records[1]
        else:
            text = str(key).strip()
            if "|" not in text:
                raise ValueError("AntibodyNode key must be 'VH|VL' or a FASTA path/text containing VH and VL.")
            vh, vl = text.split("|", 1)
        return cls(vh, vl, parent=parent, last_action=last_action, last_prob=last_prob)

    def has_reward(self) -> bool:
        return True

    def is_terminal(self) -> bool:
        return False

    def discard_unneeded_states(self) -> None:
        # ChemTSv3 MCTS defaults to discarding custom state variables after expansion.
        # Heavy/light sequences are the state itself, so keep them.
        self.clear_cache()

    def pack(self) -> dict[str, str]:
        return {"heavy_seq": self.heavy_seq, "light_seq": self.light_seq}

    @classmethod
    def unpack(cls, payload: dict[str, str]) -> "AntibodyNode":
        return cls(payload["heavy_seq"], payload["light_seq"])
