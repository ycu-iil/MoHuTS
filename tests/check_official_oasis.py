#!/usr/bin/env python3
"""Unit and golden tests for the official OASis scorer."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sqlite3
import tempfile

from reward.official_oasis import OfficialOASisScorer


CASES = ("omalizumab", "bevacizumab", "pertuzumab", "eculizumab", "certolizumab")


def parse_pair_fasta(path: Path) -> tuple[str, str]:
    sequences: list[str] = []
    current: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if current:
                sequences.append("".join(current))
                current = []
        elif line.strip():
            current.append(line.strip())
    if current:
        sequences.append("".join(current))
    if len(sequences) != 2:
        raise RuntimeError(f"Expected exactly two FASTA records in {path}, got {len(sequences)}")
    return sequences[0], sequences[1]


def build_synthetic_db(path: Path) -> None:
    conn = sqlite3.connect(path)
    conn.execute(
        "CREATE TABLE subjects "
        "(id INTEGER, CompleteHeavySeqs INTEGER, CompleteLightSeqs INTEGER, StudyPath TEXT)"
    )
    conn.execute("CREATE TABLE peptides (peptide TEXT, subject INTEGER, count INTEGER)")
    conn.execute("CREATE INDEX ix_peptides_peptide ON peptides (peptide)")

    # Ten denominator-eligible H subjects; subject 10 is excluded from hits.
    # Five denominator-eligible L subjects. Subject 1 gives exact 10% H and
    # 20% L prevalence, testing the inclusive threshold boundary.
    for subject_id in range(1, 11):
        conn.execute(
            "INSERT INTO subjects VALUES (?, ?, ?, ?)",
            (
                subject_id,
                10000,
                10000 if subject_id <= 5 else 0,
                "Corcoran_2016" if subject_id == 10 else "Other",
            ),
        )
    conn.execute("INSERT INTO peptides VALUES ('AAAAAAAAA', 1, 999)")
    # Duplicate rows and large sequence counts must not inflate subject counts.
    conn.execute("INSERT INTO peptides VALUES ('AAAAAAAAA', 1, 1)")
    # Excluded-study hits and subjects ineligible for a chain must not count.
    conn.execute("INSERT INTO peptides VALUES ('DDDDDDDDD', 10, 1)")
    conn.execute("INSERT INTO peptides VALUES ('EEEEEEEEE', 6, 1)")
    for subject_id in range(1, 6):
        conn.execute("INSERT INTO peptides VALUES ('CCCCCCCCC', ?, 1)", (subject_id,))
    conn.commit()
    conn.close()


def test_synthetic() -> dict:
    with tempfile.TemporaryDirectory() as tmp_dir:
        db_path = Path(tmp_dir) / "synthetic.db"
        build_synthetic_db(db_path)
        scorer = OfficialOASisScorer(str(db_path), min_fraction_subjects=0.10)
        assert scorer.subject_denominators == {"H": 10, "L": 5}
        assert scorer.minimum_subject_counts == {"H": 1, "L": 1}
        assert scorer.peptide_subject_count("AAAAAAAAA", "H") == 1
        assert scorer.peptide_prevalence("AAAAAAAAA", "H") == 0.10
        assert scorer.peptide_subject_count("AAAAAAAAA", "L") == 1
        assert scorer.peptide_subject_count("DDDDDDDDD", "H") == 0
        assert scorer.peptide_subject_count("EEEEEEEEE", "H") == 1
        assert scorer.peptide_subject_count("EEEEEEEEE", "L") == 0
        assert scorer.peptide_subject_count("FFFFFFFFF", "H") == 0
        above_boundary = OfficialOASisScorer(str(db_path), min_fraction_subjects=0.10001)
        assert above_boundary.score_pair("AAAAAAAAA", "AAAAAAAAA").heavy.identity == 0.0

        for heavy in ("A" * 8, "X" * 9):
            try:
                scorer.score_pair(heavy, "C" * 9)
            except ValueError:
                pass
            else:
                raise AssertionError("Invalid sequence was accepted")

        # The scorer must open an existing DB read-only.
        try:
            scorer._conn.execute("DELETE FROM peptides")
        except sqlite3.OperationalError:
            pass
        else:
            raise AssertionError("Scoring connection allowed a database write")

        # H has 1/2 human windows. L has 3/3 human windows. The paired score
        # must pool windows: (1+3)/(2+3)=0.8, not mean(0.5, 1.0)=0.75.
        result = scorer.score_pair("AAAAAAAAAC", "CCCCCCCCCCC")
        assert result.heavy.human_peptides == 1
        assert result.heavy.total_peptides == 2
        assert result.light.human_peptides == 3
        assert result.light.total_peptides == 3
        assert result.identity == 0.8
        return {
            "paired_identity": result.identity,
            "heavy_identity": result.heavy.identity,
            "light_identity": result.light.identity,
        }


def official_reference_identity(vh: str, vl: str, db_path: str, threshold: float) -> float:
    from abnumber import Chain
    from biophi.humanization.methods.humanness import OASisParams, get_chain_oasis_peptides

    params = OASisParams(oasis_db_path=db_path, min_fraction_subjects=threshold)
    heavy = get_chain_oasis_peptides(
        Chain(vh, scheme="kabat", cdr_definition="kabat", name="golden_H"),
        params,
    )
    light = get_chain_oasis_peptides(
        Chain(vl, scheme="kabat", cdr_definition="kabat", name="golden_L"),
        params,
    )
    human = sum(p.is_human(threshold) for p in heavy.values())
    human += sum(p.is_human(threshold) for p in light.values())
    return float(human / (len(heavy) + len(light)))


def test_real_db(db_path: Path, fasta_root: Path) -> dict:
    scorer = OfficialOASisScorer(str(db_path), min_fraction_subjects=0.10)
    if scorer.subject_denominators != {"H": 225, "L": 154}:
        raise AssertionError(f"Unexpected OASis v1 denominators: {scorer.subject_denominators}")

    results = {}
    for case in CASES:
        fasta = fasta_root / f"start_parental_{case}.fa"
        vh, vl = parse_pair_fasta(fasta)
        fast = scorer.score_pair(vh, vl)
        reference = official_reference_identity(vh, vl, str(db_path), 0.10)
        if abs(fast.identity - reference) > 1e-15:
            raise AssertionError(f"{case}: fast={fast.identity}, official={reference}")
        results[case] = {
            "identity": fast.identity,
            "percentile": scorer.score_pair_percentile(vh, vl),
            "heavy_identity": fast.heavy.identity,
            "light_identity": fast.light.identity,
            "human_peptides": fast.heavy.human_peptides + fast.light.human_peptides,
            "total_peptides": fast.heavy.total_peptides + fast.light.total_peptides,
        }
    return results


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--oasis-db", type=Path)
    parser.add_argument("--fasta-root", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()

    report = {"synthetic": test_synthetic()}
    if args.oasis_db or args.fasta_root:
        if not args.oasis_db or not args.fasta_root:
            raise ValueError("--oasis-db and --fasta-root must be supplied together")
        report["official_biophi_golden"] = test_real_db(args.oasis_db, args.fasta_root)
    report["status"] = "PASS"
    rendered = json.dumps(report, indent=2, sort_keys=True)
    print(rendered)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
