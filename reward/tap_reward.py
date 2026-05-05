#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
tap_reward.py
-------------
TAP (Therapeutic Antibody Profiler) 風の developability スコアを計算する
ヘルパークラス。

・ABodyBuilder2 の初期化・predict は行わない
・HumannessReward01 などの側で AB2 モデルを作成して渡す
・score_01(node, model) -> 0-1 を返す

TAP 論文 (Raybould et al., PNAS 2019) の指標:
  1. total CDR length
  2. PSH (patches of surface hydrophobicity) in CDR vicinity
  3. PPC (patches of positive charge) in CDR vicinity
  4. PNC (patches of negative charge) in CDR vicinity
  5. SFvCSP (surface Fv charge symmetry parameter)

total CDR length はメトリクスとしては計算するが、TAP スコアには使わない。
PSH / PPC / PNC / SFvCSP の 4 指標を「閾値ベタ切り無し」の連続スケールに変換し、
その平均値を TAP スコア（0-1）とする。

NOTE:
  ログ上 PSH が 200 以上になりやすく、従来のガウス型変換 (exp(-0.5*z^2)) だと
  psh_score が 1e-4 付近へ飽和して TAP が 0.1 付近に固まりやすい場合がある。
  そこで PSH の変換を tail の重い Laplace 型 (exp(-|z|)) に切り替えられる
  オプションを追加（デフォルトは 'laplace'）。
"""

from __future__ import annotations

import math
import os
import tempfile
from dataclasses import dataclass
from typing import TYPE_CHECKING, Dict, List, Optional, Tuple

import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.PDB.Polypeptide import is_aa
from Bio.SeqUtils import seq1

if TYPE_CHECKING:
    try:
        from ImmuneBuilder.model import Model as AB2Model  # type: ignore
        from Bio.PDB.Residue import Residue
        from Bio.PDB.Atom import Atom
        from Bio.PDB.Model import Model as BioModel
    except ImportError:  # 開発時の型チェック用
        AB2Model = object  # type: ignore
        Residue = object   # type: ignore
        Atom = object      # type: ignore
        BioModel = object  # type: ignore


# Kyte & Doolittle hydropathy scale
_KD_SCALE: Dict[str, float] = {
    "I": 4.5,
    "V": 4.2,
    "L": 3.8,
    "F": 2.8,
    "C": 2.5,
    "M": 1.9,
    "A": 1.8,
    "G": -0.4,
    "T": -0.7,
    "S": -0.8,
    "W": -0.9,
    "Y": -1.3,
    "P": -1.6,
    "H": -3.2,
    "E": -3.5,
    "Q": -3.5,
    "D": -3.5,
    "N": -3.5,
    "K": -3.9,
    "R": -4.5,
}

# Max ASA (Gly-X-Gly extended) 用の近似表
_MAX_ASA: Dict[str, float] = {
    "A": 129.0,
    "R": 274.0,
    "N": 195.0,
    "D": 193.0,
    "C": 167.0,
    "Q": 225.0,
    "E": 223.0,
    "G": 104.0,
    "H": 224.0,
    "I": 197.0,
    "L": 201.0,
    "K": 236.0,
    "M": 224.0,
    "F": 240.0,
    "P": 159.0,
    "S": 155.0,
    "T": 172.0,
    "W": 285.0,
    "Y": 263.0,
    "V": 174.0,
}

# バックボーン原子
_BACKBONE_ATOMS = {"N", "CA", "C", "O", "OXT"}


@dataclass
class _ResidueData:
    """1 残基ぶんの構造 & 物性情報（内部用）。"""

    chain_id: str
    resseq: int
    icode: str
    aa: str

    exposed: bool          # surface-exposed (side chain ASArel >= 0.075)
    in_cdr: bool
    in_anchor: bool        # CDR アンカー残基 (26,39,55,66,104,118)

    residue: "Residue"
    coords: np.ndarray     # (N_atom, 3) heavy-atom coordinates

    side_chain_asa: float
    rel_side_chain_asa: float
    hydro_norm: float      # 正規化済み疎水性 (1-2)
    charge: float          # 塩橋補正前後の電荷

    in_salt_bridge: bool = False


class TapReward01:
    """
    TAP 論文に基づく developability スコア計算ヘルパー。

    使い方:
        tap = TapReward01()
        model = humanness._get_or_create_ab2_model(node)
        score = tap.score_01(node, model)  # 0-1

    AB2 の初期化や predict() は一切行わず、渡された AB2 モデルから
    一時 PDB を作成し Biopython でパースして解析する。
    """

    # --- Table 2 (242 CST) の閾値（スケーリングの目安としてのみ使用） ----
    _L_MIN: float = 54.0
    _L_MAX: float = 60.0

    # PSH (CDR vicinity, Kyte & Doolittle)
    _PSH_LOW_AMBER_MIN: float = 83.84
    _PSH_LOW_AMBER_MAX: float = 100.71
    _PSH_HIGH_AMBER_MIN: float = 156.20
    _PSH_HIGH_AMBER_MAX: float = 173.85
    _PSH_RED_LOW_MAX: float = 83.84
    _PSH_RED_HIGH_MIN: float = 173.85

    # PPC (CDR vicinity)
    _PPC_AMBER_MIN: float = 1.25
    _PPC_RED_MIN: float = 3.16

    # PNC (CDR vicinity)
    _PNC_AMBER_MIN: float = 1.84
    _PNC_RED_MIN: float = 3.50

    # SFvCSP
    _SFVCSP_AMBER_MIN: float = -20.40
    _SFVCSP_AMBER_MAX: float = -6.30
    _SFVCSP_RED_MAX: float = -20.40

    def __init__(
        self,
        # 幾何・物性パラメータ
        surface_rel_cutoff: float = 0.075,
        cdr_vicinity_radius: float = 4.0,
        patch_max_dist: float = 7.5,
        salt_bridge_max_dist: float = 3.2,
        # PSH 連続スコア形状
        #   - "gauss": 従来 (exp(-0.5*z^2))
        #   - "laplace": tail が重い (exp(-|z|)) -> 遠い領域で飽和しにくく差が出やすい
        psh_shape: str = "laplace",
        # 「red 閾値位置」での PSH スコア（小さいほど急峻、大きいほど緩やか）
        psh_target_red: float = 0.1,
        # flag 値（flags フィールド用。score_01 では使わない）
        flag_green: float = 1.0,
        flag_amber: float = 0.5,
        flag_red: float = 0.0,
    ) -> None:
        # 疎水性スケールを 1-2 に線形正規化
        kd_vals = list(_KD_SCALE.values())
        kd_min, kd_max = min(kd_vals), max(kd_vals)
        span = kd_max - kd_min if kd_max > kd_min else 1.0
        self._hydro_norm: Dict[str, float] = {
            aa: 1.0 + (val - kd_min) / span for aa, val in _KD_SCALE.items()
        }
        self._hydro_default = 1.5
        self._hydro_gly = self._hydro_norm.get("G", 1.5)

        # Shrake–Rupley で SASA を計算
        self._sr = ShrakeRupley()
        self._asa_atom_key: Optional[str] = None

        self.surface_rel_cutoff = float(surface_rel_cutoff)
        self.cdr_vicinity_radius = float(cdr_vicinity_radius)
        self.patch_max_dist = float(patch_max_dist)
        self.salt_bridge_max_dist = float(salt_bridge_max_dist)

        self.psh_shape = str(psh_shape).lower().strip()
        self.psh_target_red = float(psh_target_red)

        self._flag_green = float(flag_green)
        self._flag_amber = float(flag_amber)
        self._flag_red = float(flag_red)

    # =====================================================
    # 公開 API
    # =====================================================

    def score_01(self, node, ab2_model: "AB2Model | None") -> float:
        """
        TAP に基づく developability スコア (0-1) を返す。

        ・ab2_model が None の場合は 0.0
        ・PSH / PPC / PNC / SFvCSP の 4 指標を連続的に 0-1 へ変換し、
          その幾何平均を返す
        ・total CDR length はスコアには使わず、メトリクスとしてのみ計算
        """
        if ab2_model is None:
            return 0.0

        # node ごとに TAP 計算結果をキャッシュ
        if hasattr(node, "_tap_metrics_cache"):
            metrics = node._tap_metrics_cache  # type: ignore[assignment]
        else:
            metrics = self._compute_metrics(ab2_model)
            node._tap_metrics_cache = metrics  # type: ignore[assignment]

        # --- デバッグ出力 ---
        try:
            print(
                getattr(node, "name", "<noname>"),
                metrics["psh_cdr_vicinity"],
                metrics["ppc_cdr_vicinity"],
                metrics["pnc_cdr_vicinity"],
                metrics["sfvcsp"],
            )
        except Exception:
            pass
        # --------------------

        psh = float(metrics["psh_cdr_vicinity"])
        ppc = float(metrics["ppc_cdr_vicinity"])
        pnc = float(metrics["pnc_cdr_vicinity"])
        sfv = float(metrics["sfvcsp"])

        subs = [
            self._psh_score(psh),
            self._ppc_score(ppc),
            self._pnc_score(pnc),
            self._sfvcsp_score(sfv),
        ]

        subs = [self._clamp01(x) for x in subs]
        if not subs:
            return 0.0

        prod = 1.0
        for x in subs:
            prod *= x
        score = prod ** (1.0 / len(subs))
        return float(self._clamp01(score))

    # =====================================================
    # 内部: TAP メトリクス計算
    # =====================================================

    def _compute_metrics(self, ab2_model: "AB2Model") -> Dict[str, object]:
        biopy_model = self._ab2_to_biopy_model(ab2_model)
        if biopy_model is None:
            return self._empty_metrics("failed to parse AB2 model to Biopython")

        residues = self._build_residue_table(biopy_model)
        if not residues:
            return self._empty_metrics("no residues in Fv model")

        self._detect_and_mark_salt_bridges(residues)

        cdr_vic_idxs = self._cdr_vicinity_indices(residues)

        total_cdr_len = float(sum(1 for r in residues if r.in_cdr))

        patch_cutoff_sq = self.patch_max_dist ** 2
        psh = self._pairwise_patch_score(
            residues,
            cdr_vic_idxs,
            value_selector=lambda r: r.hydro_norm,
            cutoff_sq=patch_cutoff_sq,
        )
        ppc = self._pairwise_patch_score(
            residues,
            cdr_vic_idxs,
            value_selector=lambda r: abs(r.charge) if r.charge > 0.0 else 0.0,
            cutoff_sq=patch_cutoff_sq,
        )
        pnc = self._pairwise_patch_score(
            residues,
            cdr_vic_idxs,
            value_selector=lambda r: abs(r.charge) if r.charge < 0.0 else 0.0,
            cutoff_sq=patch_cutoff_sq,
        )

        qH = sum(r.charge for r in residues if r.exposed and r.chain_id == "H")
        qL = sum(r.charge for r in residues if r.exposed and r.chain_id == "L")
        sfv = float(qH * qL)

        flags = {
            "total_cdr_length": self._flag_total_cdr_length(total_cdr_len),
            "psh_cdr_vicinity": self._flag_psh(psh),
            "ppc_cdr_vicinity": self._flag_ppc(ppc),
            "pnc_cdr_vicinity": self._flag_pnc(pnc),
            "sfvcsp": self._flag_sfvcsp(sfv),
        }

        return {
            "total_cdr_length": total_cdr_len,
            "psh_cdr_vicinity": psh,
            "ppc_cdr_vicinity": ppc,
            "pnc_cdr_vicinity": pnc,
            "sfvcsp": sfv,
            "flags": flags,
        }

    def _empty_metrics(self, reason: str = "") -> Dict[str, object]:
        if reason:
            print(f"[TAP] empty metrics: {reason}")
        return {
            "total_cdr_length": 0.0,
            "psh_cdr_vicinity": 0.0,
            "ppc_cdr_vicinity": 0.0,
            "pnc_cdr_vicinity": 0.0,
            "sfvcsp": 0.0,
            "flags": {
                "total_cdr_length": "red",
                "psh_cdr_vicinity": "red",
                "ppc_cdr_vicinity": "red",
                "pnc_cdr_vicinity": "red",
                "sfvcsp": "red",
            },
        }

    # =====================================================
    # AB2 → Biopython Model 変換
    # =====================================================

    def _ab2_to_biopy_model(self, ab2_model: "AB2Model") -> Optional["BioModel"]:
        tmp_path: Optional[str] = None
        try:
            with tempfile.NamedTemporaryFile(suffix=".pdb", delete=False) as tmp:
                tmp_path = tmp.name
            ab2_model.save(tmp_path)

            parser = PDBParser(QUIET=True)
            structure = parser.get_structure("ab2", tmp_path)
            try:
                biopy_model = next(structure.get_models())
            except StopIteration:
                return None
            return biopy_model
        except Exception as e:
            print(f"[TAP] _ab2_to_biopy_model failed: {e}")
            return None
        finally:
            if tmp_path and os.path.exists(tmp_path):
                try:
                    os.unlink(tmp_path)
                except Exception:
                    pass

    # =====================================================
    # Residue table & SASA
    # =====================================================

    def _detect_asa_atom_key(self, model: "BioModel") -> Optional[str]:
        for atom in model.get_atoms():
            if atom.xtra:
                for k, v in atom.xtra.items():
                    if isinstance(v, (int, float)):
                        return k
        return None

    def _build_residue_table(self, biopy_model: "BioModel") -> List[_ResidueData]:
        self._sr.compute(biopy_model, level="A")
        if self._asa_atom_key is None:
            self._asa_atom_key = self._detect_asa_atom_key(biopy_model)
        asa_key = self._asa_atom_key

        residues: List[_ResidueData] = []
        any_exposed = False

        for chain in biopy_model:
            cid = str(chain.id).strip()
            if cid not in ("H", "L"):
                continue

            for res in chain:
                if not is_aa(res, standard=True):
                    continue

                resname = res.get_resname()
                try:
                    aa = seq1(resname).upper()
                except Exception:
                    aa = "X"

                _, resseq, icode = res.id
                resseq = int(resseq)
                icode = str(icode or "")

                coords_list = []
                for atom in res:
                    element = getattr(atom, "element", "").strip()
                    if element == "H":
                        continue
                    coords_list.append(atom.get_coord())
                coords = (
                    np.vstack(coords_list).astype(float)
                    if coords_list
                    else np.zeros((0, 3), dtype=float)
                )

                side_chain_asa = 0.0
                if asa_key is not None:
                    for atom in res:
                        name = atom.get_name().strip()
                        if name in _BACKBONE_ATOMS:
                            continue
                        asa_val = atom.xtra.get(asa_key, 0.0)
                        try:
                            side_chain_asa += float(asa_val)
                        except Exception:
                            pass

                max_asa = _MAX_ASA.get(aa)
                if max_asa and max_asa > 0.0:
                    rel_sc_asa = side_chain_asa / max_asa
                else:
                    rel_sc_asa = 0.0

                exposed = rel_sc_asa >= self.surface_rel_cutoff

                in_cdr = self._is_cdr_imgt(resseq, icode)
                in_anchor = self._is_anchor_imgt(resseq, icode)

                hydro_norm = self._hydro_norm.get(aa, self._hydro_default)
                charge = self._base_charge(aa)

                rd = _ResidueData(
                    chain_id=cid,
                    resseq=resseq,
                    icode=icode,
                    aa=aa,
                    exposed=exposed,
                    in_cdr=in_cdr,
                    in_anchor=in_anchor,
                    residue=res,
                    coords=coords,
                    side_chain_asa=side_chain_asa,
                    rel_side_chain_asa=rel_sc_asa,
                    hydro_norm=hydro_norm,
                    charge=charge,
                )
                residues.append(rd)
                if exposed:
                    any_exposed = True

        if residues and not any_exposed:
            for r in residues:
                r.exposed = True

        return residues

    @staticmethod
    def _is_cdr_imgt(resseq: int, icode: str) -> bool:
        if 27 <= resseq <= 38:
            return True
        if 56 <= resseq <= 65:
            return True
        if 105 <= resseq <= 117:
            return True
        if resseq in (111, 112) and (icode or "").strip():
            return True
        return False

    @staticmethod
    def _is_anchor_imgt(resseq: int, icode: str) -> bool:
        return resseq in (26, 39, 55, 66, 104, 118)

    # =====================================================
    # 塩橋検出
    # =====================================================

    def _detect_and_mark_salt_bridges(self, residues: List[_ResidueData]) -> None:
        pos_candidates: List[Tuple[int, List["Atom"]]] = []
        neg_candidates: List[Tuple[int, List["Atom"]]] = []

        for idx, r in enumerate(residues):
            if not r.exposed:
                continue

            if r.aa in ("K", "R") and r.charge > 0.0:
                atoms: List["Atom"] = []
                for atom in r.residue:
                    name = atom.get_name().strip()
                    if r.aa == "K" and name == "NZ":
                        atoms.append(atom)
                    elif r.aa == "R" and name in ("NE", "NH1", "NH2"):
                        atoms.append(atom)
                if atoms:
                    pos_candidates.append((idx, atoms))

            elif r.aa in ("D", "E") and r.charge < 0.0:
                atoms = []
                for atom in r.residue:
                    name = atom.get_name().strip()
                    if r.aa == "D" and name in ("OD1", "OD2"):
                        atoms.append(atom)
                    elif r.aa == "E" and name in ("OE1", "OE2"):
                        atoms.append(atom)
                if atoms:
                    neg_candidates.append((idx, atoms))

        cutoff_sq = self.salt_bridge_max_dist ** 2

        for pi, pos_atoms in pos_candidates:
            for ni, neg_atoms in neg_candidates:
                found = False
                for a in pos_atoms:
                    ac = a.get_coord()
                    for b in neg_atoms:
                        bc = b.get_coord()
                        d2 = float(np.dot(ac - bc, ac - bc))
                        if d2 <= cutoff_sq:
                            residues[pi].in_salt_bridge = True
                            residues[ni].in_salt_bridge = True
                            found = True
                            break
                    if found:
                        break

        for r in residues:
            if r.in_salt_bridge:
                r.charge = 0.0
                r.hydro_norm = self._hydro_gly

    # =====================================================
    # CDR vicinity
    # =====================================================

    def _cdr_vicinity_indices(self, residues: List[_ResidueData]) -> List[int]:
        seeds = [i for i, r in enumerate(residues) if r.exposed and (r.in_cdr or r.in_anchor)]
        if not seeds:
            return []

        cdr_vic: set[int] = set(seeds)
        exposed_idxs = [i for i, r in enumerate(residues) if r.exposed]
        cutoff_sq = self.cdr_vicinity_radius ** 2

        for i in exposed_idxs:
            if i in cdr_vic:
                continue
            ri = residues[i]
            if ri.coords.size == 0:
                continue

            in_vic = False
            for j in seeds:
                rj = residues[j]
                if rj.coords.size == 0:
                    continue
                for ac in ri.coords:
                    for bc in rj.coords:
                        d2 = float(np.dot(ac - bc, ac - bc))
                        if d2 <= cutoff_sq:
                            in_vic = True
                            break
                    if in_vic:
                        break
                if in_vic:
                    break

            if in_vic:
                cdr_vic.add(i)

        return sorted(cdr_vic)

    # =====================================================
    # Patch スコア
    # =====================================================

    @staticmethod
    def _pairwise_patch_score(
        residues: List[_ResidueData],
        idxs: List[int],
        value_selector,
        cutoff_sq: float,
    ) -> float:
        n = len(idxs)
        if n < 2:
            return 0.0

        total = 0.0
        for ii in range(n):
            i = idxs[ii]
            ri = residues[i]
            vi = float(value_selector(ri))
            if vi <= 0.0 or ri.coords.size == 0:
                continue

            for jj in range(ii + 1, n):
                j = idxs[jj]
                rj = residues[j]
                vj = float(value_selector(rj))
                if vj <= 0.0 or rj.coords.size == 0:
                    continue

                min_d2: Optional[float] = None
                for ac in ri.coords:
                    for bc in rj.coords:
                        d2 = float(np.dot(ac - bc, ac - bc))
                        if (min_d2 is None) or (d2 < min_d2):
                            min_d2 = d2
                if min_d2 is None or min_d2 > cutoff_sq or min_d2 <= 0.0:
                    continue

                total += (vi * vj) / min_d2

        return total

    # =====================================================
    # flag 判定
    # =====================================================

    def _flag_total_cdr_length(self, L: float) -> str:
        if L <= 0.0:
            return "red"
        if L < self._L_MIN or L > self._L_MAX:
            return "red"
        return "green"

    def _flag_psh(self, psh: float) -> str:
        if psh <= 0.0:
            return "red"
        if psh <= self._PSH_RED_LOW_MAX or psh >= self._PSH_RED_HIGH_MIN:
            return "red"
        if (self._PSH_LOW_AMBER_MIN <= psh <= self._PSH_LOW_AMBER_MAX) or (
            self._PSH_HIGH_AMBER_MIN <= psh <= self._PSH_HIGH_AMBER_MAX
        ):
            return "amber"
        return "green"

    def _flag_ppc(self, ppc: float) -> str:
        if ppc >= self._PPC_RED_MIN:
            return "red"
        if ppc >= self._PPC_AMBER_MIN:
            return "amber"
        return "green"

    def _flag_pnc(self, pnc: float) -> str:
        if pnc >= self._PNC_RED_MIN:
            return "red"
        if pnc >= self._PNC_AMBER_MIN:
            return "amber"
        return "green"

    def _flag_sfvcsp(self, sfv: float) -> str:
        if sfv <= self._SFVCSP_RED_MAX:
            return "red"
        if self._SFVCSP_AMBER_MIN <= sfv <= self._SFVCSP_AMBER_MAX:
            return "amber"
        return "green"

    # =====================================================
    # 連続スコア
    # =====================================================

    @staticmethod
    def _clamp01(x: float) -> float:
        return max(0.0, min(1.0, float(x)))

    def _psh_score(self, psh: float) -> float:
        """
        PSH 連続スコア。

        - gauss:   exp(-0.5*(d/width)^2)
        - laplace: exp(-(d/scale))

        `psh_target_red` は「red 閾値位置 (d=d_red) でのスコア」を指定する。
        """
        psh = max(psh, 0.0)

        center = 0.5 * (self._PSH_LOW_AMBER_MAX + self._PSH_HIGH_AMBER_MIN)

        d_red_low = max(center - self._PSH_RED_LOW_MAX, 0.0)
        d_red_high = max(self._PSH_RED_HIGH_MIN - center, 0.0)
        d_red = max(d_red_low, d_red_high)
        if d_red <= 0.0:
            return 1.0

        target_red = float(max(min(self.psh_target_red, 0.99), 1e-6))
        dist = abs(psh - center)

        if self.psh_shape == "gauss":
            width = d_red / math.sqrt(-2.0 * math.log(target_red))
            if width <= 0.0:
                return 1.0
            z = dist / width
            return math.exp(-0.5 * z * z)

        # default: laplace
        denom = math.log(1.0 / target_red)
        if denom <= 0.0:
            return 1.0
        scale = d_red / denom
        if scale <= 0.0:
            return 1.0
        z = dist / scale
        return math.exp(-z)

    def _ppc_score(self, ppc: float) -> float:
        x = max(ppc, 0.0)
        if x <= 0.0:
            return 1.0

        amber = max(self._PPC_AMBER_MIN, 1e-6)
        target_amber = 0.3
        scale = amber / math.sqrt(1.0 / max(target_amber, 1e-6) - 1.0)

        t = x / scale
        return 1.0 / (1.0 + t * t)

    def _pnc_score(self, pnc: float) -> float:
        x = max(pnc, 0.0)
        if x <= 0.0:
            return 1.0

        amber = max(self._PNC_AMBER_MIN, 1e-6)
        target_amber = 0.3
        scale = amber / math.sqrt(1.0 / max(target_amber, 1e-6) - 1.0)

        t = x / scale
        return 1.0 / (1.0 + t * t)

    def _sfvcsp_score(self, sfv: float) -> float:
        x = abs(sfv)
        if x <= 0.0:
            return 1.0

        amber = max(abs(self._SFVCSP_AMBER_MIN), 1e-6)
        target_amber = 0.3
        scale = amber / math.sqrt(1.0 / max(target_amber, 1e-6) - 1.0)

        t = x / scale
        return 1.0 / (1.0 + t * t)

    # =====================================================
    # 電荷
    # =====================================================

    @staticmethod
    def _base_charge(aa: str) -> float:
        if aa in ("D", "E"):
            return -1.0
        if aa in ("K", "R"):
            return +1.0
        if aa == "H":
            return +0.1
        return 0.0
