from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Tuple, Optional, Literal

import math
from Bio.PDB import ShrakeRupley, Structure


_AA3_TO_1: Dict[str, str] = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
    "MSE": "M",
    "HSD": "H",
    "HSE": "H",
    "HSP": "H",
}


LiabilityType = Literal[
    "deamidation",
    "isomerization",
    "oxidation",
    "glycosylation",
    "fragmentation",
    "extra_cys",
    "other",
]


@dataclass
class LiabilityMotif:
    """One motif and its liability classification."""

    name: str
    motif: str
    liab_type: LiabilityType
    severity: Literal["high", "medium", "low"]


@dataclass
class LiabilityHit:
    chain_id: str
    imgts: List[Tuple[str, int]]
    motif: LiabilityMotif
    exposure: Literal["buried", "partial", "exposed"]
    germline_flag: bool
    therapeutic_flag: bool


class LapReward01:
    """Score sequence liability motifs using structural solvent exposure."""

    def __init__(
        self,
        liability_table: Optional[List[LiabilityMotif]] = None,
        germline_db: Optional[Dict[Tuple[str, int, str], bool]] = None,
        therapeutic_db: Optional[Dict[Tuple[str, int, str], bool]] = None,
        sasa_exposed_threshold: float = 0.075,
    ) -> None:
        if liability_table is None:
            liability_table = self._default_liability_table()
        self.liability_table = liability_table

        self.germline_db = germline_db or {}
        self.therapeutic_db = therapeutic_db or {}
        self.sasa_exposed_threshold = float(sasa_exposed_threshold)

    def score_01(self, node, ab2_model) -> float:
        """Score a node and its supplied ABodyBuilder2 model."""
        if ab2_model is None:
            return 0.0

        try:
            structure = self._ab2_to_biopy_structure(ab2_model)
            if structure is None:
                return 0.0

            sasa_map = self._compute_relative_sasa(structure)

            hits = self._detect_liabilities(structure, sasa_map)

            return self._hits_to_score(hits)
        except Exception as e:
            print(f"[LAP] score_01 failed: {e}")
            return 0.0

    def _default_liability_table(self) -> List[LiabilityMotif]:
        """Return the built-in illustrative subset of liability motifs."""
        motifs: List[LiabilityMotif] = []

        motifs.append(
            LiabilityMotif(
                name="Asn_deamidation_high_NG",
                motif="NG",
                liab_type="deamidation",
                severity="high",
            )
        )
        motifs.append(
            LiabilityMotif(
                name="Asn_deamidation_high_NS",
                motif="NS",
                liab_type="deamidation",
                severity="high",
            )
        )

        motifs.append(
            LiabilityMotif(
                name="N_glycosylation_NXT",
                motif="NXT",
                liab_type="glycosylation",
                severity="high",
            )
        )
        motifs.append(
            LiabilityMotif(
                name="N_glycosylation_NXS",
                motif="NXS",
                liab_type="glycosylation",
                severity="high",
            )
        )

        motifs.append(
            LiabilityMotif(
                name="Met_oxidation_M",
                motif="M",
                liab_type="oxidation",
                severity="medium",
            )
        )

        motifs.append(
            LiabilityMotif(
                name="Trp_oxidation_W",
                motif="W",
                liab_type="oxidation",
                severity="medium",
            )
        )

        motifs.append(
            LiabilityMotif(
                name="extra_cys_C",
                motif="C",
                liab_type="extra_cys",
                severity="high",
            )
        )

        return motifs

    def _ab2_to_biopy_structure(self, ab2_model) -> Optional[Structure.Structure]:
        """Save an ABodyBuilder2 model to PDB and parse it with Biopython."""
        from Bio.PDB import PDBParser
        import tempfile, os

        tmp_path = None
        try:
            with tempfile.NamedTemporaryFile(suffix=".pdb", delete=False) as tmp:
                tmp_path = tmp.name
            ab2_model.save(tmp_path)
            parser = PDBParser(QUIET=True)
            structure = parser.get_structure("ab2", tmp_path)
            return structure
        except Exception as e:
            print(f"[LAP] _ab2_to_biopy_structure failed: {e}")
            return None
        finally:
            if tmp_path and os.path.exists(tmp_path):
                try:
                    os.unlink(tmp_path)
                except Exception:
                    pass

    def _compute_relative_sasa(
        self, structure: Structure.Structure
    ) -> Dict[Tuple[str, int, str], float]:
        """Map (chain, residue number, insertion code) to approximate relative SASA."""
        sr = ShrakeRupley()
        sr.compute(structure, level="R")

        sasa_abs: Dict[Tuple[str, int, str], float] = {}
        resname_map: Dict[Tuple[str, int, str], str] = {}
        max_per_resname: Dict[str, float] = {}

        for model in structure:
            for chain in model:
                cid = chain.id
                for res in chain:
                    hetfield, resseq, icode = res.id

                    if hetfield != " ":
                        continue
                    if not hasattr(res, "sasa"):
                        continue
                    sasa = float(res.sasa)
                    key = (cid, int(resseq), (icode or "").strip())
                    resname = res.get_resname().strip()
                    sasa_abs[key] = sasa
                    resname_map[key] = resname
                    if resname not in max_per_resname or sasa > max_per_resname[resname]:
                        max_per_resname[resname] = sasa

        rel_map: Dict[Tuple[str, int, str], float] = {}
        for key, sasa in sasa_abs.items():
            resname = resname_map[key]
            max_sasa = max_per_resname.get(resname, 1.0)
            rel = sasa / max_sasa if max_sasa > 0 else 0.0
            rel_map[key] = rel

        return rel_map

    def _detect_liabilities(
        self,
        structure: Structure.Structure,
        sasa_map: Dict[Tuple[str, int, str], float],
    ) -> List[LiabilityHit]:
        """Find motifs in H/L chains and classify their solvent exposure."""
        hits: List[LiabilityHit] = []

        try:
            model = next(structure.get_models())
        except StopIteration:
            return hits

        for chain_id in ("H", "L"):
            if chain_id not in [c.id for c in model]:
                continue
            chain = model[chain_id]

            residues: List[Tuple[int, str, str, float]] = []
            for res in chain:
                hetfield, resseq, icode = res.id
                if hetfield != " ":
                    continue
                resname = res.get_resname().strip()
                aa = self._resname_to_aa(resname)
                if aa == "X":
                    continue
                key = (chain_id, int(resseq), (icode or "").strip())
                rel_sasa = sasa_map.get(key, 0.0)
                residues.append((int(resseq), (icode or "").strip(), aa, rel_sasa))

            if not residues:
                continue

            residues.sort(key=lambda x: (x[0], x[1]))
            seq = "".join(r[2] for r in residues)

            for motif in self.liability_table:
                mlen = len(motif.motif)
                pattern = motif.motif

                if len(seq) < mlen:
                    continue

                for i in range(0, len(seq) - mlen + 1):
                    window = seq[i : i + mlen]
                    if not self._match_motif(window, pattern):
                        continue

                    slice_res = residues[i : i + mlen]
                    imgts: List[Tuple[str, int]] = []
                    sasa_vals: List[float] = []
                    for resseq, icode, aa, rel_sasa in slice_res:
                        imgts.append(("", resseq))
                        sasa_vals.append(rel_sasa)

                    if not imgts:
                        continue

                    if not sasa_vals:
                        exposure: Literal["buried", "partial", "exposed"] = "buried"
                    else:
                        mn = min(sasa_vals)
                        mx = max(sasa_vals)
                        thr = self.sasa_exposed_threshold
                        if mx < thr:
                            exposure = "buried"
                        elif mn >= thr:
                            exposure = "exposed"
                        else:
                            exposure = "partial"

                    germ_flag = False
                    ther_flag = False
                    for _, pos in imgts:
                        k = (chain_id, pos, motif.name)
                        if self.germline_db.get(k, False):
                            germ_flag = True
                        if self.therapeutic_db.get(k, False):
                            ther_flag = True

                    hits.append(
                        LiabilityHit(
                            chain_id=chain_id,
                            imgts=imgts,
                            motif=motif,
                            exposure=exposure,
                            germline_flag=germ_flag,
                            therapeutic_flag=ther_flag,
                        )
                    )

        return hits

    def _resname_to_aa(self, resname: str) -> str:
        """Convert a residue name to one letter; return X for unknown residues."""
        resname = resname.upper()
        return _AA3_TO_1.get(resname, "X")

    def _match_motif(self, window: str, pattern: str) -> bool:
        """Match literal residue motifs, with X as a wildcard."""
        if len(window) != len(pattern):
            return False

        for wc, pc in zip(window, pattern):
            if pc == "X":
                continue
            if wc != pc:
                return False
        return True

    def _hits_to_score(self, hits: List[LiabilityHit]) -> float:
        """Convert exposure-adjusted liability severity L to 1 / (1 + L)."""
        if not hits:
            return 1.0

        def sev_weight(sev: str) -> float:
            if sev == "high":
                return 1.0
            if sev == "medium":
                return 0.5
            return 0.25

        total = 0.0
        for h in hits:
            w = sev_weight(h.motif.severity)

            if h.exposure == "buried":
                w *= 0.2
            elif h.exposure == "partial":
                w *= 0.7

            if h.germline_flag:
                w *= 0.3
            if h.therapeutic_flag:
                w *= 0.5

            total += w

        score = 1.0 / (1.0 + total)
        return float(max(0.0, min(1.0, score)))
