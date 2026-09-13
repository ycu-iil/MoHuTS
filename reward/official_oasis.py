"""Fast, paper-faithful OASis identity scoring.

This module reproduces the OASis identity definition from Prihoda et al.
(2022) and the BioPhi reference implementation against OASis_9mers_v1.db.
It deliberately does not use the legacy peptide-subject-ID percentile code.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
import math
import os
from pathlib import Path
import sqlite3
from typing import Iterable


PEPTIDE_LENGTH = 9
DEFAULT_MIN_FRACTION_SUBJECTS = 0.10
EXCLUDED_STUDY = "Corcoran_2016"
VALID_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")


@dataclass(frozen=True)
class OASisChainResult:
    chain_type: str
    human_peptides: int
    total_peptides: int
    identity: float


@dataclass(frozen=True)
class OASisPairResult:
    heavy: OASisChainResult
    light: OASisChainResult
    identity: float
    min_fraction_subjects: float
    heavy_subject_denominator: int
    light_subject_denominator: int


def _normalize_sequence(sequence: str, label: str) -> str:
    seq = "".join((sequence or "").split()).upper()
    invalid = sorted(set(seq) - VALID_AA)
    if invalid:
        raise ValueError(f"{label} contains non-canonical amino acids: {invalid}")
    if len(seq) < PEPTIDE_LENGTH:
        raise ValueError(f"{label} must contain at least {PEPTIDE_LENGTH} residues")
    return seq


def _windows(sequence: str) -> list[str]:
    return [sequence[i : i + PEPTIDE_LENGTH] for i in range(len(sequence) - PEPTIDE_LENGTH + 1)]


class OfficialOASisScorer:
    """Compute paired OASis identity using the official BioPhi v1 DB semantics.

    BioPhi's released implementation counts all chain-eligible subjects in the
    denominator, while excluding Corcoran_2016 from peptide hits. This legacy
    detail is retained here for exact compatibility with OASis_9mers_v1.
    """

    def __init__(
        self,
        oasis_db: str,
        min_fraction_subjects: float = DEFAULT_MIN_FRACTION_SUBJECTS,
    ) -> None:
        db_path = Path(os.path.expandvars(os.path.expanduser(oasis_db))).resolve()
        if not db_path.is_file():
            raise FileNotFoundError(f"OASis database not found: {db_path}")
        if not 0.0 < float(min_fraction_subjects) < 1.0:
            raise ValueError("min_fraction_subjects must be between 0 and 1")

        self.db_path = str(db_path)
        self.min_fraction_subjects = float(min_fraction_subjects)
        self._conn = sqlite3.connect(
            f"file:{db_path}?mode=ro",
            uri=True,
            check_same_thread=False,
        )
        self._conn.execute("PRAGMA query_only = ON")
        self._subjects_by_peptide: dict[str, frozenset[int]] = {}

        self._subject_denominators = {
            "H": self._count_denominator("Heavy"),
            "L": self._count_denominator("Light"),
        }
        self._eligible_hit_subjects = {
            "H": self._load_hit_subjects("Heavy"),
            "L": self._load_hit_subjects("Light"),
        }
        if not all(self._subject_denominators.values()):
            raise RuntimeError(f"Invalid OASis subject denominators: {self._subject_denominators}")

    @property
    def subject_denominators(self) -> dict[str, int]:
        return dict(self._subject_denominators)

    @property
    def minimum_subject_counts(self) -> dict[str, int]:
        return {
            chain: math.ceil(self.min_fraction_subjects * denominator)
            for chain, denominator in self._subject_denominators.items()
        }

    @property
    def cached_peptide_count(self) -> int:
        return len(self._subjects_by_peptide)

    def _count_denominator(self, chain_label: str) -> int:
        row = self._conn.execute(
            f"SELECT COUNT(*) FROM subjects WHERE Complete{chain_label}Seqs >= 10000"
        ).fetchone()
        return int(row[0])

    def _load_hit_subjects(self, chain_label: str) -> frozenset[int]:
        rows = self._conn.execute(
            f"SELECT id FROM subjects "
            f"WHERE Complete{chain_label}Seqs >= 10000 AND StudyPath <> ?",
            (EXCLUDED_STUDY,),
        ).fetchall()
        return frozenset(int(row[0]) for row in rows)

    def _load_missing_peptides(self, peptides: Iterable[str]) -> None:
        missing = sorted(set(peptides) - set(self._subjects_by_peptide))
        if not missing:
            return

        # Stay below SQLite's commonly configured 999-parameter limit.
        for offset in range(0, len(missing), 900):
            chunk = missing[offset : offset + 900]
            placeholders = ",".join("?" for _ in chunk)
            rows = self._conn.execute(
                f"SELECT peptide, subject FROM peptides WHERE peptide IN ({placeholders})",
                tuple(chunk),
            ).fetchall()
            grouped: dict[str, set[int]] = defaultdict(set)
            for peptide, subject in rows:
                grouped[str(peptide)].add(int(subject))
            for peptide in chunk:
                self._subjects_by_peptide[peptide] = frozenset(grouped.get(peptide, ()))

    @staticmethod
    def _normalize_chain_type(chain_type: str) -> str:
        chain = (chain_type or "").strip().upper()
        if chain in {"H", "HEAVY"}:
            return "H"
        if chain in {"L", "K", "LIGHT", "KAPPA", "LAMBDA"}:
            return "L"
        raise ValueError(f"Unsupported chain type: {chain_type!r}")

    def peptide_subject_count(self, peptide: str, chain_type: str) -> int:
        chain = self._normalize_chain_type(chain_type)
        pep = _normalize_sequence(peptide, "peptide")
        if len(pep) != PEPTIDE_LENGTH:
            raise ValueError(f"OASis peptide must be exactly {PEPTIDE_LENGTH} residues")
        self._load_missing_peptides([pep])
        return len(self._subjects_by_peptide[pep] & self._eligible_hit_subjects[chain])

    def peptide_prevalence(self, peptide: str, chain_type: str) -> float:
        chain = self._normalize_chain_type(chain_type)
        return self.peptide_subject_count(peptide, chain) / self._subject_denominators[chain]

    def _score_chain(self, sequence: str, chain_type: str) -> OASisChainResult:
        chain = self._normalize_chain_type(chain_type)
        seq = _normalize_sequence(sequence, f"{chain} sequence")
        peptides = _windows(seq)
        self._load_missing_peptides(peptides)
        eligible = self._eligible_hit_subjects[chain]
        denominator = self._subject_denominators[chain]
        human = sum(
            (len(self._subjects_by_peptide[peptide] & eligible) / denominator)
            >= self.min_fraction_subjects
            for peptide in peptides
        )
        return OASisChainResult(
            chain_type=chain,
            human_peptides=int(human),
            total_peptides=len(peptides),
            identity=float(human / len(peptides)),
        )

    def score_pair(self, heavy_sequence: str, light_sequence: str) -> OASisPairResult:
        heavy = self._score_chain(heavy_sequence, "H")
        light = self._score_chain(light_sequence, "L")
        total = heavy.total_peptides + light.total_peptides
        human = heavy.human_peptides + light.human_peptides
        return OASisPairResult(
            heavy=heavy,
            light=light,
            identity=float(human / total),
            min_fraction_subjects=self.min_fraction_subjects,
            heavy_subject_denominator=self._subject_denominators["H"],
            light_subject_denominator=self._subject_denominators["L"],
        )

    def score_pair_identity(self, heavy_sequence: str, light_sequence: str) -> float:
        return self.score_pair(heavy_sequence, light_sequence).identity

    def score_pair_percentile(self, heavy_sequence: str, light_sequence: str) -> float:
        """Return the official therapeutic-mAb percentile for reporting only."""
        identity = self.score_pair_identity(heavy_sequence, light_sequence)
        try:
            from biophi.humanization.methods.stats import get_oasis_percentile
        except ImportError as exc:  # pragma: no cover - runtime environment check
            raise RuntimeError("BioPhi is required to calculate OASis percentile") from exc
        return float(
            get_oasis_percentile(
                chain_type="mean",
                oasis_identity=identity,
                min_fraction_subjects=self.min_fraction_subjects,
            )
        )
