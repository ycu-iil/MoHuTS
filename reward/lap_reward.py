# reward/lap_reward.py
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Tuple, Optional, Literal

import math
from Bio.PDB import ShrakeRupley, Structure

# 標準アミノ酸 (＋代表的な非標準残基) の 3-letter → 1-letter 対応
_AA3_TO_1: Dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D",
    "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
    "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
    "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    # よく出る非標準残基
    "MSE": "M",  # selenomethionine → M 扱い
    "HSD": "H", "HSE": "H", "HSP": "H",  # protonation の違う His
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
    """Antibody Liability Reference の 1 行に相当するエントリ (最小版)"""
    name: str             # 例: "Asn_deamidation_high"
    motif: str            # 例: "NG", "N[ST]" のような簡易パターン
    liab_type: LiabilityType
    severity: Literal["high", "medium", "low"]
    # IMGT region 制約があればここに追加しても良い（CDR のみに限定など）


@dataclass
class LiabilityHit:
    chain_id: str               # "H" or "L"
    imgts: List[Tuple[str, int]]  # [(region, pos), ...] などに拡張可
    motif: LiabilityMotif
    exposure: Literal["buried", "partial", "exposed"]
    germline_flag: bool
    therapeutic_flag: bool


class LapReward01:
    """
    LAP: Liability Antibody Profiler 風の 0–1 スコアを返すクラス

    - 公開 API: score_01(node, ab2_model)
      * node: heavy_seq, light_seq を持つオブジェクト
      * ab2_model: ABodyBuilder2 のモデル (HumannessReward01 から渡す)

    実装方針:
        1. AB2 モデルを PDB に save → Bio.PDB.Structure へパース
        2. Shrake-Rupley で残基ごとに SASA を計算し、同じ残基種内で正規化
        3. H/L チェーンの残基を (resseq, icode) 順に並べて一次配列を構築
        4. その一次配列上で Liability motif を探索
        5. motif に含まれる残基の relative SASA から、buried/partial/exposed を判定
        6. 重み付き合計から 0–1 スコアを計算
    """

    def __init__(
        self,
        liability_table: Optional[List[LiabilityMotif]] = None,
        # germline / therapeutic flag 用のテーブルは外部から dict で注入する設計
        germline_db: Optional[Dict[Tuple[str, int, str], bool]] = None,
        therapeutic_db: Optional[Dict[Tuple[str, int, str], bool]] = None,
        sasa_exposed_threshold: float = 0.075,  # relative SASA 7.5%
    ) -> None:
        # Liability Reference （最小サンプル。実運用では JSON/CSV から読み込むのを推奨）
        if liability_table is None:
            liability_table = self._default_liability_table()
        self.liability_table = liability_table

        # (chain_id, pos, motif.name) -> flag
        self.germline_db = germline_db or {}
        self.therapeutic_db = therapeutic_db or {}
        self.sasa_exposed_threshold = float(sasa_exposed_threshold)

    # ------------------------------------------------------------------
    # 公開 API
    # ------------------------------------------------------------------
    def score_01(self, node, ab2_model) -> float:
        """
        TAP と同じシグネチャ:
            - node: heavy_seq, light_seq を持つオブジェクト
            - ab2_model: ABodyBuilder2 のモデル
        """
        if ab2_model is None:
            return 0.0

        try:
            # 1) AB2 → Bio.PDB.Structure
            structure = self._ab2_to_biopy_structure(ab2_model)
            if structure is None:
                return 0.0

            # 2) SASA を計算し、residue 単位の relative SASA を得る
            sasa_map = self._compute_relative_sasa(structure)
            # key: (chain_id, resseq, icode) -> relative SASA (0–1)

            # 3) 構造から一次配列と SASA を同じ座標系で扱いながら liability motif を検出
            hits = self._detect_liabilities(structure, sasa_map)

            # 4) hit のリストから 0–1 スコアへ
            return self._hits_to_score(hits)
        except Exception as e:
            print(f"[LAP] score_01 failed: {e}")
            return 0.0

    # ------------------------------------------------------------------
    # 内部: Liability Reference（簡易版）
    # ------------------------------------------------------------------
    def _default_liability_table(self) -> List[LiabilityMotif]:
        """
        論文 Table 1 に相当する Liability Reference の簡易版。
        ここでは代表的なモチーフだけをサンプルとして埋めておく。
        本番環境では JSON / CSV からフルテーブルを読み込む形に差し替えてください。
        """
        motifs: List[LiabilityMotif] = []

        # Asn deamidation (high severity) の一部例
        motifs.append(LiabilityMotif(
            name="Asn_deamidation_high_NG",
            motif="NG",
            liab_type="deamidation",
            severity="high",
        ))
        motifs.append(LiabilityMotif(
            name="Asn_deamidation_high_NS",
            motif="NS",
            liab_type="deamidation",
            severity="high",
        ))

        # N-linked glycosylation motif NXS/T
        motifs.append(LiabilityMotif(
            name="N_glycosylation_NXT",
            motif="NXT",   # X != P など細かい条件は後で強化
            liab_type="glycosylation",
            severity="high",
        ))
        motifs.append(LiabilityMotif(
            name="N_glycosylation_NXS",
            motif="NXS",
            liab_type="glycosylation",
            severity="high",
        ))

        # Met oxidation
        motifs.append(LiabilityMotif(
            name="Met_oxidation_M",
            motif="M",
            liab_type="oxidation",
            severity="medium",
        ))

        # Trp oxidation
        motifs.append(LiabilityMotif(
            name="Trp_oxidation_W",
            motif="W",
            liab_type="oxidation",
            severity="medium",
        ))

        # Extra cysteine (high severity)
        motifs.append(LiabilityMotif(
            name="extra_cys_C",
            motif="C",
            liab_type="extra_cys",
            severity="high",
        ))

        # 必要に応じて motif を追加してください
        return motifs

    # ------------------------------------------------------------------
    # AB2 → Bio.PDB.Structure 変換
    # ------------------------------------------------------------------
    def _ab2_to_biopy_structure(self, ab2_model) -> Optional[Structure.Structure]:
        """
        TAP 実装と同様に、ABodyBuilder2 モデルから Bio.PDB.Structure を作る。
        ここでは ab2_model.save(tmp.pdb) → PDBParser という素朴な方法にしておく。
        """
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

    # ------------------------------------------------------------------
    # SASA 計算（absolute → relative）
    # ------------------------------------------------------------------
    def _compute_relative_sasa(
        self, structure: Structure.Structure
    ) -> Dict[Tuple[str, int, str], float]:
        """
        Shrake-Rupley で残基毎の absolute SASA を計算 → 各残基で relative SASA を近似。
        戻り値:
          (chain_id, resseq, icode) -> relative_sasa (0–1)
        """
        sr = ShrakeRupley()
        sr.compute(structure, level="R")

        # absolute SASA と resname を保持
        sasa_abs: Dict[Tuple[str, int, str], float] = {}
        resname_map: Dict[Tuple[str, int, str], str] = {}
        max_per_resname: Dict[str, float] = {}

        for model in structure:
            for chain in model:
                cid = chain.id
                for res in chain:
                    hetfield, resseq, icode = res.id
                    # HETATM や水はスキップ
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

    # ------------------------------------------------------------------
    # Liability 検出（構造から一次配列＋SASAを同時に扱う）
    # ------------------------------------------------------------------
    def _detect_liabilities(
        self,
        structure: Structure.Structure,
        sasa_map: Dict[Tuple[str, int, str], float],
    ) -> List[LiabilityHit]:
        """
        Bio.PDB.Structure の H/L チェーンから一次配列を作り、
        その配列上で motif を探索しつつ、対応する残基の SASA を
        sasa_map から引いて露出度を評価する。
        """
        hits: List[LiabilityHit] = []

        try:
            model = next(structure.get_models())
        except StopIteration:
            return hits

        # H, L の 2 チェーンのみを見る
        for chain_id in ("H", "L"):
            if chain_id not in [c.id for c in model]:
                continue
            chain = model[chain_id]

            # 残基リスト: (resseq, icode, aa1, rel_sasa)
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

            # IMGT 相当の番号順（AB2 の numbering_scheme="imgt" を想定）
            residues.sort(key=lambda x: (x[0], x[1]))
            seq = "".join(r[2] for r in residues)

            # 各 motif について配列を走査
            for motif in self.liability_table:
                mlen = len(motif.motif)
                pattern = motif.motif

                if len(seq) < mlen:
                    continue

                for i in range(0, len(seq) - mlen + 1):
                    window = seq[i:i + mlen]
                    if not self._match_motif(window, pattern):
                        continue

                    # 対応する残基スライス
                    slice_res = residues[i:i + mlen]
                    imgts: List[Tuple[str, int]] = []
                    sasa_vals: List[float] = []
                    for resseq, icode, aa, rel_sasa in slice_res:
                        imgts.append(("", resseq))   # region 名は空でキープ
                        sasa_vals.append(rel_sasa)

                    if not imgts:
                        continue

                    # 露出度分類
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

                    # germline / therapeutic flag 判定
                    germ_flag = False
                    ther_flag = False
                    for _, pos in imgts:
                        k = (chain_id, pos, motif.name)
                        if self.germline_db.get(k, False):
                            germ_flag = True
                        if self.therapeutic_db.get(k, False):
                            ther_flag = True

                    hits.append(LiabilityHit(
                        chain_id=chain_id,
                        imgts=imgts,
                        motif=motif,
                        exposure=exposure,        # "buried" / "partial" / "exposed"
                        germline_flag=germ_flag,
                        therapeutic_flag=ther_flag,
                    ))

        return hits

    # ------------------------------------------------------------------
    # 3-letter → 1-letter
    # ------------------------------------------------------------------
    def _resname_to_aa(self, resname: str) -> str:
        """3-letter residue name → 1-letter。未知は 'X'。"""
        resname = resname.upper()
        return _AA3_TO_1.get(resname, "X")

    # ------------------------------------------------------------------
    # motif マッチ（簡易: 固定文字列＋ 'X' = ワイルドカード）
    # ------------------------------------------------------------------
    def _match_motif(self, window: str, pattern: str) -> bool:
        """
        現状は「ほぼ固定文字列」のみを想定した簡易マッチ。
        将来: NXS/T のようなパターンはここを正規表現 or 独自パーサで扱う。
        """
        if len(window) != len(pattern):
            return False

        for wc, pc in zip(window, pattern):
            if pc == "X":
                # 任意 AA
                continue
            if wc != pc:
                return False
        return True

    # ------------------------------------------------------------------
    # Hit → 0–1 スコア
    # ------------------------------------------------------------------
    def _hits_to_score(self, hits: List[LiabilityHit]) -> float:
        """
        LAP 論文は「スコア」というより「Liability をフラグ付きで列挙」する設計なので、
        ここでは developability を 0–1 で表すための素朴な設計を置く：
          - severity に応じて重み: high=1.0, medium=0.5, low=0.25
          - exposed/partial のみカウント、buried はかなり減衰
          - germline/therapeutic flag が立っているものは減衰
          - 合計 L に対し score = 1 / (1 + L) で 0–1 に押し込む
        """
        if not hits:
            return 1.0

        def sev_weight(sev: str) -> float:
            if sev == "high":
                return 1.0
            if sev == "medium":
                return 0.5
            return 0.25  # low

        total = 0.0
        for h in hits:
            w = sev_weight(h.motif.severity)

            # exposure
            if h.exposure == "buried":
                w *= 0.2      # buried はあまり効かない
            elif h.exposure == "partial":
                w *= 0.7      # partial は中間

            # flags
            if h.germline_flag:
                w *= 0.3
            if h.therapeutic_flag:
                w *= 0.5

            total += w

        score = 1.0 / (1.0 + total)
        return float(max(0.0, min(1.0, score)))
