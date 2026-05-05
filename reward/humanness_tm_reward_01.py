"""
humanness_tm_reward_01.py
-------------------------
Sapiens‑mean・OASis Percentile・Tm(0‑1)・CDR-RMSD(0-1)・TAP(0-1)・LAP(0-1) を
重み付きで合成し 0‑1 報酬を返す。

CDR-RMSD は、__init__ で指定された参照配列 (start_mouse_vh/vl) の
ABodyBuilder2 モデルと、生成された配列のモデルとの間で、
フレームワーク（FR）の主鎖原子（N, CA, C, O）で剛体整列（Kabsch）した後、
各 CDR (H1-3, L1-3) の バックボーン（N, CA, C, O）RMSD を計算し、
シグモイド変換で 0-1 に正規化する。
CDR長が異なるループは計算から除外される。
"""

from __future__ import annotations
import json
import pathlib
import math
import re
from typing import List, Callable, TYPE_CHECKING

import os
import hashlib
import tempfile
import subprocess  # ★ NetMHCIIpan 呼び出し用
import numpy as np
from Bio.PDB import Superimposer, PDBParser

# ベースとなる Reward クラス（生成器がこの API を期待）
from chemtsv3.reward import Reward
# BioPhi によるヒトらしさ・OASis スコア計算
from .biophi_reward import BioPhiReward
# Tm 予測モデル（0-1 正規化された Tm スコア）
from .tm_reward import TmReward0to1
# TAP developability スコア
from .tap_reward import TapReward01
# LAP (Liability Antibody Profiler) スコア
from .lap_reward import LapReward01

# ★ Rosetta InterfaceAnalyzer (0-1)
from .rosetta_interface_reward import RosettaInterfaceReward01

# ABodyBuilder2 (ImmuneBuilder) の型ヒント用
if TYPE_CHECKING:
    try:
        from ImmuneBuilder.model import Model as AB2Model
        from Bio.PDB.Atom import Atom
    except ImportError:
        AB2Model = object  # type: ignore
        Atom = object      # type: ignore

# ── Sapiens μ・σ をロード ─────────────────────────────
_SAPIENS_PATH = pathlib.Path(__file__).with_name("sapiens_mu_sigma.json")
with _SAPIENS_PATH.open() as fp:
    _s_conf = json.load(fp)
_SAPIENS_MU = float(_s_conf["mu"])
_SAPIENS_SIG = max(float(_s_conf["sigma"]), 0.0002)

# CDR/FR 比較で使う主鎖原子
_BACKBONE_ATOMS: tuple[str, ...] = ("N", "CA", "C", "O")

# ── AGGRESCAN (Na4vSS_pair) 用定数 ────────────────────
_AGGRESCAN_A3V: dict[str, float] = {
    "I": 1.822,
    "F": 1.754,
    "V": 1.594,
    "L": 1.380,
    "Y": 1.159,
    "W": 1.037,
    "M": 0.910,
    "C": 0.604,
    "A": -0.036,
    "T": -0.159,
    "S": -0.294,
    "P": -0.334,
    "G": -0.535,
    "K": -0.931,
    "H": -1.033,
    "Q": -1.231,
    "R": -1.240,
    "N": -1.302,
    "E": -1.412,
    "D": -1.836,
}
_AGGRESCAN_HST = -0.02
_AGGRESCAN_NTERM_A3V = (_AGGRESCAN_A3V["K"] + _AGGRESCAN_A3V["R"]) / 2.0
_AGGRESCAN_CTERM_A3V = (_AGGRESCAN_A3V["D"] + _AGGRESCAN_A3V["E"]) / 2.0


def _aggrescan_window_size(seq_len: int) -> int:
    if seq_len <= 75:
        return 5
    if seq_len <= 175:
        return 7
    if seq_len <= 300:
        return 9
    return 11


def _aggrescan_a4v_profile(seq: str) -> list[float]:
    seq = (seq or "").strip().upper()
    if not seq:
        return []

    a3v = [_AGGRESCAN_A3V[aa] for aa in seq]
    window = _aggrescan_window_size(len(seq))
    max_window = len(seq) + 2  # 仮想末端 2 残基込み
    if window > max_window:
        window = max_window if (max_window % 2 == 1) else max_window - 1
        window = max(1, window)

    half = window // 2
    ext = [_AGGRESCAN_NTERM_A3V] + a3v + [_AGGRESCAN_CTERM_A3V]

    first_center = half
    last_center = len(seq) - half + 1

    center_values: dict[int, float] = {}
    for residue_idx in range(first_center, last_center + 1):
        win = ext[residue_idx - half: residue_idx + half + 1]
        center_values[residue_idx] = sum(win) / float(window)

    first_val = center_values[first_center]
    last_val = center_values[last_center]

    profile: list[float] = []
    for residue_idx in range(1, len(seq) + 1):
        if residue_idx < first_center:
            profile.append(first_val)
        elif residue_idx > last_center:
            profile.append(last_val)
        else:
            profile.append(center_values[residue_idx])

    return profile


def _aggrescan_na4vss(seq: str) -> float:
    profile = _aggrescan_a4v_profile(seq)
    if not profile:
        return 0.0
    return (sum(profile) / float(len(profile))) * 100.0


class HumannessReward01(Reward):
    """
    Sapiens(ヒトらしさ) + OASis(9‑mer prevalence) + 予測 Tm + CDR-RMSD +
    TAP developability + LAP (liability) (+ MHC) (+ Rosetta) を 0‑1 スケールで合成して返す。
    """
    def __init__(self,
                 oasis_db: str,
                 w_sapiens: float = 0.4,
                 w_oasis:   float = 0.0,
                 w_tm:      float = 0.2,
                 w_cdr_rmsd: float = 0.4,
                 tm_model:  str | None = None,
                 tm_model_path: str | None = None,
                 # ABodyBuilder2 オプション
                 ab2_enable: bool = False,
                 ab2_out_dir: str | None = None,
                 ab2_overwrite: bool = False,
                 ab2_numbering: str = "imgt",
                 # 参照（スタート）抗体配列
                 start_mouse_vh: str | None = None,
                 start_mouse_vl: str | None = None,
                 # CDR RMSD スケーリング上限
                 cdr_rmsd_max: float = 5.0,
                 # TAP 重み（0 のままなら TAP 無効）
                 w_tap: float = 0.0,
                 # LAP 重み（0 のままなら LAP 無効）
                 w_lap: float = 0.0,
                 # ★ NetMHCIIpan (%Rank_EL) 重み（0 のままなら無効）
                 w_mhc: float = 0.0,
                 # ★ Rosetta InterfaceAnalyzer (0-1) 重み（0 のままなら無効）
                 w_rosetta: float = 0.0,
                 # ★ RosettaInterfaceReward01 に渡す引数 dict（w_rosetta>0 のとき必須）
                 rosetta_args: dict | None = None,
                 # ★ NetMHCIIpan 実行ファイルパス
                 netmhcii_bin: str | None = "/data/yoshimura/project/netMHCIIpan/netMHCIIpan-4.3/netMHCIIpan",
                 # ★ メジャー DRB1 パネル
                 netmhcii_alleles: list[str] | None = None,
                 # ★ Humatch(CNN_H と CNN_L の幾何平均, 0-1) 重み（0 のままなら無効）
                 w_humatch: float = 0.0,
                 # ★ Humatch-classify 実行パス（未指定なら環境変数 HUMATCH_BIN）
                 humatch_bin: str | None = None,
                 # ★ AGGRESCAN Na4vSS_pair 重み（0 のままなら無効）
                 w_aggrescan: float = 0.0,
                ):
        # BioPhi を使った Sapiens / OASis 評価器
        self._bio_phi = BioPhiReward(oasis_db)

        # 各サブスコアの重み（あとで正規化される）
        self.w_sapiens  = w_sapiens
        self.w_oasis    = w_oasis
        self.w_humatch  = w_humatch
        self.w_tm       = w_tm
        self.w_cdr_rmsd = w_cdr_rmsd
        self.w_tap      = w_tap
        self.w_lap      = w_lap
        self.w_mhc      = w_mhc      # ★ NetMHC 用
        self.w_rosetta  = w_rosetta  # ★ Rosetta 用
        self.w_aggrescan = w_aggrescan  # ★ AGGRESCAN 用

        # Tm 予測モデル（0-1 スコアを返すラッパ）。w_tm=0 ならモデルファイル不要。
        self._tm_pred = None
        if self.w_tm > 0.0:
            tm_model_final = tm_model_path or tm_model
            if tm_model_final is None:
                raise ValueError("tm_model_path (or tm_model) is required when w_tm > 0.")
            self._tm_pred = TmReward0to1(model_path=tm_model_final)

        # Humatch 実行設定
        self._humatch_bin = humatch_bin or os.environ.get("HUMATCH_BIN")
        self._humatch_cache: dict[str, float] = {}

        # ★ AGGRESCAN 用
        self._aggrescan_cache: dict[str, float] = {}
        # start_mouse_vh/vl がある場合は VH-primary + pair-guardrail を使う。
        # ない場合は従来どおり Na4vSS_pair の fixed-anchor sigmoid にフォールバックする。
        self._aggrescan_parent_h: float | None = None
        self._aggrescan_parent_pair: float | None = None
        # 25抗体 calibration panel の empirical IQR
        self._aggrescan_h_half_gap = 5.211315
        self._aggrescan_pair_guard_half_gap = 3.973924
        # 後方互換のための fallback anchor（旧 Na4vSS_pair 実装）
        self._aggrescan_midpoint = 0.295
        self._aggrescan_half_gap = 0.583
        if start_mouse_vh and start_mouse_vl:
            try:
                _parent_h = _aggrescan_na4vss(start_mouse_vh)
                _parent_l = _aggrescan_na4vss(start_mouse_vl)
                _parent_pair = ((len(start_mouse_vh) * _parent_h) + (len(start_mouse_vl) * _parent_l)) / float(len(start_mouse_vh) + len(start_mouse_vl))
                self._aggrescan_parent_h = float(_parent_h)
                self._aggrescan_parent_pair = float(_parent_pair)
            except Exception as e:
                print(f"[AGGRESCAN] failed to initialize parental baseline: {e}")
                self._aggrescan_parent_h = None
                self._aggrescan_parent_pair = None

        # ---- Humatch デバッグ用（該当箇所以外の挙動は変えない） ----
        # start_mouse_vh/vl を保持（H/L が固定されていないか、どれだけ変異したか確認用）
        self._start_mouse_vh = start_mouse_vh or ""
        self._start_mouse_vl = start_mouse_vl or ""
        # Humatch 出力ダンプの重複抑制（同一 key は 1 回だけ書き出し）
        self._humatch_debug_dumped: set[str] = set()

        # CDR-RMSD のスケーリング上限
        self.cdr_rmsd_max = max(0.1, cdr_rmsd_max)

        # TAP / LAP developability スコア用ヘルパ
        self._tap_reward: TapReward01 | None = None
        self._lap_reward: LapReward01 | None = None

        # ★ Rosetta 用ヘルパ
        self._rosetta_reward: RosettaInterfaceReward01 | None = None

        # ★ NetMHCIIpan 用設定
        self._netmhcii_bin = netmhcii_bin
        default_alleles = [
            "DRB1_0101",
            "DRB1_0301",
            "DRB1_0401",
            "DRB1_0701",
            "DRB1_0801",
            "DRB1_1101",
            "DRB1_1301",
            "DRB1_1501",
        ]
        self._netmhcii_alleles = netmhcii_alleles or default_alleles

        # AB2（モデリング副作用フック）
        self._ab2_enable    = bool(ab2_enable)
        self._ab2_overwrite = bool(ab2_overwrite)
        self._ab2_numbering = ab2_numbering
        self._ab2_dir = None
        self._ab2 = None
        self._ab2_seen = set()  # sha1(VH|VL)

        # CDR/FR RMSD 用
        self._start_mouse_cdr_atoms: dict[str, list["Atom"]] | None = None
        self._start_mouse_fr_atom_map: dict[tuple[str,int,str,str], "Atom"] | None = None
        self._ab2_superimposer: Superimposer | None = None

        # AB2 による 3D モデリング関連の初期化
        if self._ab2_enable:
            out_dir = (ab2_out_dir or "sandbox/abodybuilder2")
            out_dir = os.path.expandvars(out_dir)
            self._ab2_dir = pathlib.Path(out_dir)
            self._ab2_dir.mkdir(parents=True, exist_ok=True)
            try:
                from ImmuneBuilder import ABodyBuilder2
                # 引数は numbering_scheme（旧: numbering）
                self._ab2 = ABodyBuilder2(numbering_scheme=self._ab2_numbering)
                self._ab2_superimposer = Superimposer()
                print(f"[AB2] enable: out_dir={self._ab2_dir} numbering={self._ab2_numbering}")

                # 参照マウス CDR/FR 原子を準備（CDR-RMSD を使うときだけ）
                if self.w_cdr_rmsd > 0.0 and start_mouse_vh and start_mouse_vl:
                    try:
                        print(f"[CDR-RMSD] Modeling start mouse (VH:{len(start_mouse_vh)}, VL:{len(start_mouse_vl)})")
                        m_ref = self._ab2.predict({'H': start_mouse_vh, 'L': start_mouse_vl})
                        self._start_mouse_cdr_atoms = self._extract_all_cdr_ca_atoms(m_ref)
                        self._start_mouse_fr_atom_map = self._extract_fr_backbone_atom_map(m_ref)

                        if self._start_mouse_cdr_atoms and self._start_mouse_fr_atom_map:
                            example_len = len(self._start_mouse_cdr_atoms.get('H1', []))
                            print(f"[CDR-RMSD] Start mouse CDR atoms extracted (e.g., H1: {example_len} atoms)")
                        else:
                            print("[CDR-RMSD] Reference extraction empty. Disabling CDR-RMSD.")
                            raise RuntimeError("Failed to extract CDR/FR backbone atoms from reference model.")
                    except Exception as e:
                        print(f"[CDR-RMSD] Failed to model/extract start mouse, disabling CDR-RMSD reward: {e}")
                        self.w_cdr_rmsd = 0.0
                elif self.w_cdr_rmsd > 0.0:
                    print("[CDR-RMSD] w_cdr_rmsd > 0.0 but start_mouse_vh/vl not provided. Disabling CDR-RMSD reward.")
                    self.w_cdr_rmsd = 0.0

            except Exception as e:
                print(f"[AB2] init failed -> disabled: {e}")
                self._ab2_enable = False
                self.w_cdr_rmsd = 0.0

        # TAP ヘルパー初期化（AB2 無効なら TAP も無効化）
        if self.w_tap > 0.0:
            if not self._ab2_enable:
                print("[TAP] w_tap > 0.0 but AB2 is disabled. Disabling TAP reward.")
                self.w_tap = 0.0
            else:
                try:
                    self._tap_reward = TapReward01()
                    print(f"[TAP] enable: w_tap={self.w_tap}")
                except Exception as e:
                    print(f"[TAP] init failed -> TAP reward disabled: {e}")
                    self._tap_reward = None
                    self.w_tap = 0.0

        # LAP ヘルパー初期化（AB2 無効なら LAP も無効化）
        if self.w_lap > 0.0:
            if not self._ab2_enable:
                print("[LAP] w_lap > 0.0 but AB2 is disabled. Disabling LAP reward.")
                self.w_lap = 0.0
            else:
                try:
                    self._lap_reward = LapReward01()
                    print(f"[LAP] enable: w_lap={self.w_lap}")
                except Exception as e:
                    print(f"[LAP] init failed -> LAP reward disabled: {e}")
                    self._lap_reward = None
                    self.w_lap = 0.0

        # ★ Rosetta ヘルパー初期化（AB2 必須）
        if self.w_rosetta > 0.0:
            if not self._ab2_enable:
                print("[RosettaIA] w_rosetta > 0.0 but AB2 is disabled. Disabling Rosetta reward.")
                self.w_rosetta = 0.0
            elif not rosetta_args:
                print("[RosettaIA] w_rosetta > 0.0 but rosetta_args not provided. Disabling Rosetta reward.")
                self.w_rosetta = 0.0
            else:
                try:
                    self._rosetta_reward = RosettaInterfaceReward01(**rosetta_args)
                    print(f"[RosettaIA] enable: w_rosetta={self.w_rosetta}")
                except Exception as e:
                    print(f"[RosettaIA] init failed -> Rosetta reward disabled: {e}")
                    self._rosetta_reward = None
                    self.w_rosetta = 0.0

        # 重み正規化（Sapiens/OASis/HumatchHL/Tm/CDR-RMSD/TAP/LAP/MHC/Rosetta の合計を 1 に）
        w_total = (self.w_sapiens + self.w_oasis + self.w_humatch + self.w_tm +
                   self.w_cdr_rmsd + self.w_tap + self.w_lap +
                   self.w_mhc + self.w_rosetta + self.w_aggrescan)
        if w_total > 0.0:
            self.w_sapiens  /= w_total
            self.w_oasis    /= w_total
            self.w_humatch  /= w_total
            self.w_tm       /= w_total
            self.w_cdr_rmsd /= w_total
            self.w_tap      /= w_total
            self.w_lap      /= w_total
            self.w_mhc      /= w_total
            self.w_rosetta  /= w_total
            self.w_aggrescan /= w_total
            print("[Reward] Weights normalized (Sapiens/OASis/HumatchHL/Tm/CDR-RMSD/TAP/LAP/MHC/RosettaIA/AGGRESCAN): "
                  f"{self.w_sapiens:.2f} / {self.w_oasis:.2f} / "
                  f"{self.w_humatch:.2f} / {self.w_tm:.2f} / {self.w_cdr_rmsd:.2f} / "
                  f"{self.w_tap:.2f} / {self.w_lap:.2f} / "
                  f"{self.w_mhc:.2f} / {self.w_rosetta:.2f} / {self.w_aggrescan:.2f}")

    # ---------- generator が呼ぶ 2 メソッド ----------
    def objective_functions(self) -> List[Callable]:
        # 既存 9 本 + 必要時のみ AGGRESCAN を追加
        funcs = [
            self._sapiens_01,
            self._oasis_01,
            self._humatch_hl_01,  # ★ Humatch (CNN_H と CNN_L の幾何平均)
            self._tm_01,
            self._cdr_rmsd_01,
            self._tap_01,
            self._lap_01,
            self._mhc_01,      # ★ NetMHCIIpan (%Rank_EL)
            self._rosetta_01,  # ★ Rosetta InterfaceAnalyzer
        ]
        if self.w_aggrescan > 0.0:
            funcs.append(self._aggrescan_na4vss_pair_01)  # ★ AGGRESCAN Na4vSS_pair
        return funcs

    def reward_from_objective_values(self, values: List[float]) -> float:
        # 個別の目的関数値（0-1）から、最終的な reward（0-1）を組み立てる
        s = float(values[0]) if len(values) > 0 else 0.0
        o = float(values[1]) if len(values) > 1 else 0.0
        h = float(values[2]) if len(values) > 2 else 0.0  # ★ HumatchHL
        t = float(values[3]) if len(values) > 3 else 0.0
        c = float(values[4]) if len(values) > 4 else 0.0
        p = float(values[5]) if len(values) > 5 else 0.0  # TAP
        l = float(values[6]) if len(values) > 6 else 0.0  # LAP
        m = float(values[7]) if len(values) > 7 else 0.0  # ★ MHC (%Rank_EL)
        r = float(values[8]) if len(values) > 8 else 0.0  # ★ Rosetta (0-1)
        a = float(values[9]) if len(values) > 9 else 0.0  # ★ AGGRESCAN Na4vSS_pair (0-1)

        return ((s ** self.w_sapiens) *
                (o ** self.w_oasis) *
                (h ** self.w_humatch) *
                (t ** self.w_tm) *
                (c ** self.w_cdr_rmsd) *
                (p ** self.w_tap) *
                (l ** self.w_lap) *
                (m ** self.w_mhc) *
                (r ** self.w_rosetta) *
                (a ** self.w_aggrescan))

    # ---------- AB2モデル取得 ----------
    def _get_or_create_ab2_model(self, node) -> "AB2Model" | None:
        """ node に AB2 モデルをキャッシュしつつ取得 """
        if hasattr(node, "_ab2_model_cache"):
            return node._ab2_model_cache
        if not (self._ab2_enable and self._ab2):
            node._ab2_model_cache = None
            return None
        try:
            m = self._ab2.predict({'H': node.heavy_seq, 'L': node.light_seq})
            node._ab2_model_cache = m
            return m
        except Exception:
            node._ab2_model_cache = None
            return None

    # ---------- CDR バックボーン原子抽出 ----------
    def _extract_all_cdr_ca_atoms(self, model: "AB2Model") -> dict[str, list["Atom"]] | None:
        if not model:
            return None

        structural_model = None
        if hasattr(model, "model") and hasattr(model.model, "chains"):
            structural_model = model.model
        elif hasattr(model, "chains"):
            structural_model = model
        else:
            tmp_path = None
            try:
                with tempfile.NamedTemporaryFile(suffix=".pdb", delete=False) as tmp:
                    tmp_path = tmp.name
                model.save(tmp_path)

                parser = PDBParser(QUIET=True)
                structure = parser.get_structure("ab2", tmp_path)
                try:
                    mdl = next(structure.get_models())
                except StopIteration:
                    print("[AB2] _extract_all_cdr_ca_atoms: Fallback failed (no models).")
                    return None

                def in_cdr_imgt(resseq: int, icode: str, which: str) -> bool:
                    if which == "1":
                        return 27 <= resseq <= 38
                    if which == "2":
                        return 56 <= resseq <= 65
                    if which == "3":
                        return (105 <= resseq <= 117) or (resseq in (111, 112) and (icode or "").strip())
                    return False

                out: dict[str, list["Atom"]] = {}
                for cid, _ in {"H": ["H1", "H2", "H3"], "L": ["L1", "L2", "L3"]}.items():
                    ids = [c.get_id() for c in mdl]
                    chain = mdl[cid] if cid in ids else None
                    if chain is None:
                        continue
                    for res in chain:
                        _, resseq, icode = res.id
                        if in_cdr_imgt(resseq, icode, "1"):
                            for an in _BACKBONE_ATOMS:
                                if res.has_id(an):
                                    out.setdefault(f"{cid}1", []).append(res[an])
                        if in_cdr_imgt(resseq, icode, "2"):
                            for an in _BACKBONE_ATOMS:
                                if res.has_id(an):
                                    out.setdefault(f"{cid}2", []).append(res[an])
                        if in_cdr_imgt(resseq, icode, "3"):
                            for an in _BACKBONE_ATOMS:
                                if res.has_id(an):
                                    out.setdefault(f"{cid}3", []).append(res[an])

                if not out:
                    print("[AB2] _extract_all_cdr_ca_atoms: Fallback (PDB→Biopython) でも CDR が見つかりませんでした。")
                    return None
                return out
            except Exception as e:
                print(f"[AB2] _extract_all_cdr_ca_atoms: Fallback failed: {e}")
                return None
            finally:
                if tmp_path and os.path.exists(tmp_path):
                    try:
                        os.unlink(tmp_path)
                    except Exception:
                        pass

        cdr_atoms: dict[str, list["Atom"]] = {}
        cdr_map = {"H": ["H1", "H2", "H3"], "L": ["L1", "L2", "L3"]}
        cdr_debug_log: list[str] = []

        try:
            for chain_id, cdr_names in cdr_map.items():
                if chain_id not in getattr(structural_model, "chains", {}):
                    cdr_debug_log.append(f"Chain {chain_id} not found in model")
                    continue
                chain = structural_model.chains[chain_id]
                cdr_debug_log.append(f"Processing Chain {chain_id}")

                for cdr_name in cdr_names:
                    if not hasattr(chain, "get_cdr"):
                        cdr_debug_log.append(f"-> {cdr_name}: chain has no get_cdr()")
                        continue
                    cdr_residues = chain.get_cdr(cdr_name)
                    if not cdr_residues:
                        cdr_debug_log.append(f"-> {cdr_name}: Not found (get_cdr returned None/empty)")
                        continue

                    atoms: list["Atom"] = []
                    for res in cdr_residues:
                        for an in _BACKBONE_ATOMS:
                            try:
                                if an in res:
                                    atoms.append(res[an])
                            except Exception:
                                pass

                    if atoms:
                        cdr_atoms[cdr_name] = atoms
                        cdr_debug_log.append(f"-> {cdr_name}: {len(atoms)} backbone atoms")
                    else:
                        cdr_debug_log.append(f"-> {cdr_name}: residues found but NO backbone atoms")

            if not cdr_atoms:
                print(f"[AB2] _extract_all_cdr_ca_atoms: No CDRs found. Debug log: {'; '.join(cdr_debug_log)}")
            return cdr_atoms
        except Exception as e:
            print(f"[AB2] _extract_all_cdr_ca_atoms failed: {e}")
            return None

    # ---------- FR バックボーン原子を IMGT 番号でキー付け ----------
    def _extract_fr_backbone_atom_map(self, model: "AB2Model") -> dict[tuple[str,int,str,str], "Atom"] | None:
        if not model:
            return None

        structural_model = None
        if hasattr(model, "model") and hasattr(model.model, "chains"):
            structural_model = model.model
        elif hasattr(model, "chains"):
            structural_model = model
        else:
            structural_model = None

        def in_cdr_imgt(resseq: int, icode: str) -> bool:
            if 27 <= resseq <= 38:
                return True
            if 56 <= resseq <= 65:
                return True
            if (105 <= resseq <= 117) or (resseq in (111, 112) and (icode or "").strip()):
                return True
            return False

        fr_map: dict[tuple[str,int,str,str], "Atom"] = {}

        try:
            if structural_model is not None and hasattr(structural_model, "chains"):
                for cid in ("H", "L"):
                    if cid not in structural_model.chains:
                        continue
                    chain = structural_model.chains[cid]

                    residues = None
                    if hasattr(chain, "residues"):
                        residues = chain.residues
                    if residues is None:
                        try:
                            residues = list(chain)
                        except Exception:
                            residues = None

                    if residues is None:
                        raise RuntimeError("chain residues not iterable")

                    for res in residues:
                        try:
                            _, resseq, icode = res.id  # type: ignore[attr-defined]
                        except Exception:
                            continue
                        if in_cdr_imgt(resseq, icode):
                            continue
                        for an in _BACKBONE_ATOMS:
                            try:
                                if an in res:
                                    key = (cid, int(resseq), str(icode or ""), an)
                                    fr_map[key] = res[an]
                            except Exception:
                                pass

                if fr_map:
                    return fr_map

            # PDB フォールバック
            tmp_path = None
            try:
                with tempfile.NamedTemporaryFile(suffix=".pdb", delete=False) as tmp:
                    tmp_path = tmp.name
                model.save(tmp_path)
                parser = PDBParser(QUIET=True)
                structure = parser.get_structure("ab2", tmp_path)
                mdl = next(structure.get_models())

                for cid in ("H", "L"):
                    ids = [c.get_id() for c in mdl]
                    chain = mdl[cid] if cid in ids else None
                    if chain is None:
                        continue
                    for res in chain:
                        _, resseq, icode = res.id
                        if in_cdr_imgt(resseq, icode):
                            continue
                        for an in _BACKBONE_ATOMS:
                            if res.has_id(an):
                                key = (cid, int(resseq), str(icode or ""), an)
                                fr_map[key] = res[an]
                return fr_map if fr_map else None
            finally:
                if tmp_path and os.path.exists(tmp_path):
                    try:
                        os.unlink(tmp_path)
                    except Exception:
                        pass
        except Exception as e:
            print(f"[AB2] _extract_fr_backbone_atom_map failed: {e}")
            return None

    def _match_fr_atoms(self,
                        ref_map: dict[tuple[str,int,str,str], "Atom"],
                        gen_map: dict[tuple[str,int,str,str], "Atom"]
                        ) -> tuple[list["Atom"], list["Atom"]]:
        if not ref_map or not gen_map:
            return ([], [])
        keys = set(ref_map.keys()) & set(gen_map.keys())
        if not keys:
            return ([], [])
        atom_order = {an: i for i, an in enumerate(_BACKBONE_ATOMS)}
        def _sort_key(k: tuple[str,int,str,str]):
            cid, resseq, icode, an = k
            return (0 if cid == "H" else 1, resseq, icode, atom_order.get(an, 99))
        keys_sorted = sorted(keys, key=_sort_key)
        ref_list = [ref_map[k] for k in keys_sorted]
        gen_list = [gen_map[k] for k in keys_sorted]
        return (ref_list, gen_list)

    # ---------- モデリング副作用（必要なら PDB 保存） ----------
    def _ab2_maybe_model(self, vh: str, vl: str, model: "AB2Model" | None) -> None:
        if not (self._ab2_enable and self._ab2_dir and model):
            return

        key = hashlib.sha1(f"{vh}|{vl}".encode()).hexdigest()[:16]
        if key in self._ab2_seen:
            return

        out_pdb = self._ab2_dir / f"{key}.pdb"
        if out_pdb.exists() and not self._ab2_overwrite:
            self._ab2_seen.add(key)
            return

        try:
            model.save(str(out_pdb))
            try:
                with (self._ab2_dir / "ab2_pairs.tsv").open("a") as fp:
                    fp.write(f"{key}\t{len(vh)}\t{len(vl)}\t{vh}|{vl}\n")
            except Exception:
                pass
            print(f"[AB2] saved {out_pdb.name} (VH:{len(vh)} VL:{len(vl)})")
        except Exception as e:
            print(f"[AB2] failed ({key}): {e}")
        finally:
            self._ab2_seen.add(key)

    # ---------- 個別スコア (すべて 0‑1) ----------
    def _sapiens_01(self, node) -> float:
        if self.w_sapiens <= 0.0:
            return 0.0
        try:
            _ = self._get_or_create_ab2_model(node)
            # if m:
            #     self._ab2_maybe_model(node.heavy_seq, node.light_seq, m)
        except Exception:
            pass

        raw = self._bio_phi._sapiens_mean(node)
        z   = (raw - _SAPIENS_MU) / _SAPIENS_SIG
        return 1.0 / (1.0 + math.exp(-z))

    def _oasis_01(self, node) -> float:
        if self.w_oasis <= 0.0:
            return 0.0
        pct = self._bio_phi._oasis_percentile(node)
        return pct / 100.0

    # ---------- Humatch (CNN_H と CNN_L の幾何平均) スコア (0-1) ----------
    def _humatch_hl_01(self, node) -> float:
        # 無効なら 0.0（w=0 なら 0**0 で中立）
        if self.w_humatch <= 0.0:
            return 0.0

        vh = getattr(node, "heavy_seq", "") or ""
        vl = getattr(node, "light_seq", "") or ""
        if not vh or not vl:
            return 0.5

        if not self._humatch_bin:
            print("[Humatch] HUMATCH_BIN not set. Returning 0.5")
            return 0.5

        # --- デバッグフラグ（環境変数でオン/オフ） ---
        # HUMATCH_DEBUG=1            : 追加ログを出す
        # HUMATCH_DEBUG_DIR=...      : 出力/入力/パース情報をファイルにダンプ（条件付き）
        # HUMATCH_DEBUG_DUMP_ALL=1   : 全ペアをダンプ（重い）
        # HUMATCH_DEBUG_WRITE_SEQ=1  : ダンプに配列本体も書く（既定は書かない）
        def _env_true(name: str, default: str = "0") -> bool:
            v = os.environ.get(name, default)
            v = (v or "").strip().lower()
            return v in ("1", "true", "yes", "y", "on")

        dbg = _env_true("HUMATCH_DEBUG", "0")
        dbg_dir = (os.environ.get("HUMATCH_DEBUG_DIR", "") or "").strip()
        dbg_dump_all = _env_true("HUMATCH_DEBUG_DUMP_ALL", "0")
        dbg_write_seq = _env_true("HUMATCH_DEBUG_WRITE_SEQ", "0")

        key = hashlib.sha1(f"{vh}|{vl}".encode()).hexdigest()[:16]

        # ここで「Humatch に渡す実際の VH/VL」が候補ごとに変わっているかを確認できる
        if dbg:
            allowed = set("ACDEFGHIKLMNPQRSTVWY")
            bad_h = sorted(set(vh) - allowed)
            bad_l = sorted(set(vl) - allowed)

            # start_mouse と同長なら差分数を出す（H/L が固定されてないか、どれだけ動いたか）
            dh = None
            dl = None
            if self._start_mouse_vh and len(self._start_mouse_vh) == len(vh):
                dh = sum(1 for a, b in zip(self._start_mouse_vh, vh) if a != b)
            if self._start_mouse_vl and len(self._start_mouse_vl) == len(vl):
                dl = sum(1 for a, b in zip(self._start_mouse_vl, vl) if a != b)

            node_name = getattr(node, "name", None) or getattr(node, "id", None) or "?"
            vh_fp = hashlib.sha1(vh.encode()).hexdigest()[:10]
            vl_fp = hashlib.sha1(vl.encode()).hexdigest()[:10]
            print(
                f"[Humatch DBG2] node={node_name} key={key} bin={self._humatch_bin} "
                f"VH(len={len(vh)}, sha1={vh_fp}, d0={dh}, bad={bad_h}, head='{vh[:12]}', tail='{vh[-12:]}') "
                f"VL(len={len(vl)}, sha1={vl_fp}, d0={dl}, bad={bad_l}, head='{vl[:12]}', tail='{vl[-12:]}')"
            )

        if key in self._humatch_cache:
            if dbg:
                print(f"[Humatch DBG2] cache_hit key={key} score={self._humatch_cache[key]:.6f}")
            return float(self._humatch_cache[key])

        env = os.environ.copy()
        # 生成側のGPU利用と競合しやすいので Humatch はCPU固定（subprocess内のみ）
        env["CUDA_VISIBLE_DEVICES"] = ""
        env.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")

        try:
            # ★変更: -s を外して -o で CSV に出す（表示丸め回避）
            # ★変更: “トップのhv確率”ではなく sum(hv1..hv7) を humanness 指標として使用
            import csv as _csv
            import io as _io

            csv_text = ""
            sum_h = None
            sum_l = None
            score = None

            with tempfile.TemporaryDirectory() as tmpdir:
                tmpdir_path = pathlib.Path(tmpdir)
                out_csv = tmpdir_path / f"humatch_{key}.csv"

                cmd = [self._humatch_bin, "-H", vh, "-L", vl, "-o", str(out_csv)]

                res = subprocess.run(
                    cmd,
                    check=True,
                    capture_output=True,
                    text=True,
                    env=env,
                    timeout=60,
                )
                txt = (res.stdout or "") + "\n" + (res.stderr or "")

                # 出力 CSV の場所を確定（実装差異に備えてフォールバック）
                csv_path = out_csv if out_csv.exists() else None
                if csv_path is None:
                    cands = list(tmpdir_path.glob("*.csv"))
                    if cands:
                        cands.sort(key=lambda p: p.stat().st_mtime)
                        csv_path = cands[-1]

                if csv_path is None or (not csv_path.exists()):
                    raise RuntimeError("Humatch output CSV not found (Humatch did not write -o output).")

                # CSV を文字列で保持（デバッグダンプ用）しつつ parse
                csv_text = csv_path.read_text()

            reader = _csv.DictReader(_io.StringIO(csv_text))
            row = next(reader, None)
            if not row:
                raise RuntimeError("Humatch output CSV is empty (no rows).")

            row_lc = {(k or "").strip().lower(): (v or "").strip() for k, v in row.items()}

            # hv1..hv7 を合計（負例があるなら 1 - p_neg に相当）
            hv_cols = sorted([k for k in row_lc.keys() if re.fullmatch(r"hv[1-7]", k)])
            # Light 側は kv*, lv* を合計（列数はモデル実装に依存するので正規表現で拾う）
            lv_cols = sorted([k for k in row_lc.keys() if re.fullmatch(r"(kv|lv)\d+", k)])

            def _to_float(v: str) -> float | None:
                try:
                    x = float(v)
                except Exception:
                    return None
                if not math.isfinite(x):
                    return None
                return x

            def _sum_cols(cols: list[str]) -> float | None:
                if not cols:
                    return None
                s = 0.0
                ok = 0
                for kcol in cols:
                    x = _to_float(row_lc.get(kcol, ""))
                    if x is None:
                        continue
                    s += x
                    ok += 1
                if ok == 0:
                    return None
                return s

            sum_h = _sum_cols(hv_cols)
            sum_l = _sum_cols(lv_cols)

            # 片側しか取れない場合はその側のみで返す（0.5 平均で半減させない）
            if (sum_h is None) and (sum_l is None):
                raise RuntimeError(
                    f"Humatch CSV does not contain hv1..hv7 nor kv*/lv* probability columns. "
                    f"header={list(row.keys())[:50]}"
                )
            elif (sum_h is not None) and (sum_l is not None):
                # ★変更点（必要最低限）: 平均 -> 幾何平均
                # H と L のどちらかが低いと score も低くなる
                score = math.sqrt(max(0.0, float(sum_h)) * max(0.0, float(sum_l)))
            elif sum_h is not None:
                score = sum_h
            else:
                score = sum_l

            score = float(max(0.0, min(1.0, score)))

            if dbg:
                # 丸め表示が原因候補にあるので 6 桁で出す
                print(
                    f"[Humatch DBG] key={key} "
                    f"sum_hv(1..7)={(-1.0 if sum_h is None else sum_h):.6f} "
                    f"sum_lv(kv*/lv*)={(-1.0 if sum_l is None else sum_l):.6f} "
                    f"HL={score:.6f} "
                    f"cols(hv={len(hv_cols)}, lv={len(lv_cols)})"
                )

            # ---- 条件付きダンプ（原因候補: humatch の stdout/stderr/CSV/フォーマット/エラー確認）----
            if dbg_dir:
                try:
                    dump_this = dbg_dump_all or (score == 0.0)
                    if dump_this and (key not in self._humatch_debug_dumped):
                        out_dir = pathlib.Path(dbg_dir)
                        out_dir.mkdir(parents=True, exist_ok=True)
                        out_path = out_dir / f"humatch_{key}.txt"
                        with out_path.open("w") as fp:
                            fp.write(f"key={key}\n")
                            fp.write(f"bin={self._humatch_bin}\n")
                            fp.write(f"cmd={self._humatch_bin} -H <VH> -L <VL> -o <OUT_CSV>\n")
                            fp.write(f"VH_len={len(vh)} VH_head={vh[:24]} VH_tail={vh[-24:]}\n")
                            fp.write(f"VL_len={len(vl)} VL_head={vl[:24]} VL_tail={vl[-24:]}\n")
                            if dbg_write_seq:
                                fp.write(f"VH={vh}\n")
                                fp.write(f"VL={vl}\n")
                            fp.write("\n---- HUMATCH STDOUT/STDERR ----\n")
                            fp.write(txt)
                            fp.write("\n\n---- HUMATCH CSV ----\n")
                            fp.write(csv_text)
                        self._humatch_debug_dumped.add(key)
                        if dbg:
                            print(f"[Humatch DBG2] dumped -> {out_path}")
                except Exception as _e:
                    if dbg:
                        print(f"[Humatch DBG2] dump failed: {_e}")

        except Exception as e:
            # 既存挙動は維持（失敗時は 0.5）しつつ、デバッグ時だけ情報を増やす
            if dbg:
                print(f"[Humatch DBG2] scoring failed: {e}")
            else:
                print(f"[Humatch] scoring failed: {e}")
            score = 0.5

        self._humatch_cache[key] = float(score)
        return float(score)

    def _tm_01(self, node) -> float:
        if self.w_tm <= 0.0 or self._tm_pred is None:
            return 0.0
        return self._tm_pred(node)

    # ---------- TAP developability スコア (0-1) ----------
    def _tap_01(self, node) -> float:
        if self.w_tap <= 0.0 or self._tap_reward is None:
            return 0.0
        m = self._get_or_create_ab2_model(node)
        if m is None:
            return 0.0
        try:
            score = float(self._tap_reward.score_01(node, m))
            return max(0.0, min(1.0, score))
        except Exception as e:
            print(f"[TAP] score_01 failed: {e}")
            return 0.0

    # ---------- LAP (liability) スコア (0-1) ----------
    def _lap_01(self, node) -> float:
        if self.w_lap <= 0.0 or self._lap_reward is None:
            return 0.0
        m = self._get_or_create_ab2_model(node)
        if m is None:
            return 0.0
        try:
            score = float(self._lap_reward.score_01(node, m))
            return max(0.0, min(1.0, score))
        except Exception as e:
            print(f"[LAP] score_01 failed: {e}")
            return 0.0

    # ---------- Rosetta InterfaceAnalyzer スコア (0-1) ----------
    def _rosetta_01(self, node) -> float:
        # 無効なら 0.0（w=0 なら 0**0 で中立）
        if self.w_rosetta <= 0.0 or self._rosetta_reward is None:
            return 0.0

        m = self._get_or_create_ab2_model(node)
        if m is None:
            # Rosetta を有効にしているのに AB2 が落ちた場合は 0.5（中立）
            return 0.5

        vh = getattr(node, "heavy_seq", "") or ""
        vl = getattr(node, "light_seq", "") or ""
        if not vh or not vl:
            return 0.5

        # ★追加: siblings があればまとめて Rosetta を投げて cache を埋める（実装がある場合のみ）
        try:
            sibs = getattr(node, "siblings", None)
            if sibs and hasattr(self._rosetta_reward, "prefetch_from_ab2_models") and self._ab2 is not None:
                ro_cache = getattr(self._rosetta_reward, "_cache", {})
                force = bool(getattr(self._rosetta_reward, "force", False))

                items = []

                # 自分自身も未計算なら入れる
                k_self = hashlib.sha1(f"{vh}|{vl}".encode()).hexdigest()[:16]
                if force or (k_self not in ro_cache):
                    items.append((vh, vl, m))

                # siblings は "VH|VL" の list を想定
                for skey in sibs:
                    if not isinstance(skey, str) or "|" not in skey:
                        continue
                    svh, svl = skey.split("|", 1)
                    if not svh or not svl:
                        continue
                    if svh == vh and svl == vl:
                        continue

                    k = hashlib.sha1(f"{svh}|{svl}".encode()).hexdigest()[:16]
                    if (not force) and (k in ro_cache):
                        continue

                    try:
                        m_s = self._ab2.predict({'H': svh, 'L': svl})
                    except Exception:
                        continue

                    items.append((svh, svl, m_s))

                if items:
                    # rosetta_interface_reward 側で並列実行（実装してある場合）
                    self._rosetta_reward.prefetch_from_ab2_models(items)

        except Exception as e:
            print(f"[RosettaIA] siblings prefetch failed: {e}")

        try:
            score = float(self._rosetta_reward.score01_from_ab2_model(vh, vl, m))
            # 0^w を避ける
            eps = 1e-6
            return float(max(eps, min(1.0 - eps, score)))
        except Exception as e:
            print(f"[RosettaIA] score01_from_ab2_model failed: {e}")
            return 0.5

    # ---------- CDR-RMSD スコア (0-1) ----------
    def _cdr_rmsd_01(self, node) -> float:
        if (self.w_cdr_rmsd <= 0.0 or
            not self._start_mouse_cdr_atoms or
            not self._start_mouse_fr_atom_map or
            not self._ab2_superimposer):
            return 0.0

        m_gen = self._get_or_create_ab2_model(node)
        if m_gen is None:
            return 0.0

        gen_cdr_atoms = self._extract_all_cdr_ca_atoms(m_gen)
        if gen_cdr_atoms is None:
            return 0.0
        gen_fr_atom_map = self._extract_fr_backbone_atom_map(m_gen)
        if not gen_fr_atom_map:
            return 0.0

        ref_fr_list, gen_fr_list = self._match_fr_atoms(self._start_mouse_fr_atom_map, gen_fr_atom_map)
        if len(ref_fr_list) < 3 or len(ref_fr_list) != len(gen_fr_list):
            return 0.0

        try:
            self._ab2_superimposer.set_atoms(ref_fr_list, gen_fr_list)
            rot, tran = self._ab2_superimposer.rotran
        except Exception:
            return 0.0

        def _coords(atoms: list["Atom"]) -> np.ndarray:
            if not atoms:
                return np.empty((0, 3), dtype=float)
            return np.vstack([a.get_coord() for a in atoms]).astype(float)

        total_rmsd = 0.0
        cdr_count = 0

        ref_cdr_atoms = self._start_mouse_cdr_atoms
        for name in ref_cdr_atoms.keys():
            ref_atoms = ref_cdr_atoms.get(name)
            gen_atoms = gen_cdr_atoms.get(name)

            if not (ref_atoms and gen_atoms):
                continue
            if len(ref_atoms) != len(gen_atoms) or len(ref_atoms) == 0:
                continue

            ref_xyz = _coords(ref_atoms)
            gen_xyz = _coords(gen_atoms)
            if ref_xyz.shape != gen_xyz.shape or ref_xyz.size == 0:
                continue

            gen_xyz_aligned = gen_xyz.dot(rot) + tran

            diff = ref_xyz - gen_xyz_aligned
            rmsd = float(np.sqrt((diff * diff).sum() / ref_xyz.shape[0]))

            total_rmsd += rmsd
            cdr_count += 1

        if cdr_count == 0:
            return 0.0

        avg_rmsd = total_rmsd / cdr_count
        scaled_rmsd = avg_rmsd / self.cdr_rmsd_max

        # 左端（avg_rmsd = 0, scaled_rmsd = 0）を 1.0 に正規化した単調減少シグモイド
        # 元の形はほぼ維持しつつ、「片側1」になるように最小限の修正だけ入れる。
        raw_score = 1.0 / (1.0 + math.exp(10.0 * (scaled_rmsd - 0.3)))
        score_at_zero = 1.0 / (1.0 + math.exp(10.0 * (0.0 - 0.3)))
        score = raw_score / score_at_zero
        return float(max(0.0, min(1.0, score)))

    # ---------- NetMHCIIpan (%Rank_EL) ベース MHC スコア (0-1, 高いほど“安全”) ----------
    def _mhc_01(self, node) -> float:
        """
        NetMHCIIpan (%Rank_EL) による「低免疫原性スコア」(0-1) を返す。

        - VH と VL を連結した配列を 15mer でスキャン
        - メジャー DRB1 アリル群に対して %Rank_EL を予測
        - %Rank_EL ≤ 2% を strong binder, 2% < Rank ≤ 10% を weak binder とみなす
        - strong を重み 1.0, weak を 0.5 として全 Rank に対する割合 load を計算
            load = (1.0 * n_strong + 0.5 * n_weak) / N
        - load（0〜1）を badness とみなし、score = exp(-alpha * load) を返す
            load=0 → score=1.0（免疫原性低い）
            load が大きいほど score は 0 に近づく
        """
        # 重み 0 or 実行ファイル未設定なら計算せず 0.0（w_mhc=0 なら 0**0 → 1 で中立）
        if self.w_mhc <= 0.0 or not self._netmhcii_bin:
            return 0.0

        vh = getattr(node, "heavy_seq", "") or ""
        vl = getattr(node, "light_seq", "") or ""
        seq = vh + vl
        if not seq:
            return 0.0

        try:
            with tempfile.TemporaryDirectory() as tmpdir:
                tmpdir_path = pathlib.Path(tmpdir)
                fasta_path = tmpdir_path / "netmhc_input.fa"
                out_path   = tmpdir_path / "netmhc_out.xls"

                # FASTA 書き出し
                with fasta_path.open("w") as f:
                    f.write(">seq\n")
                    f.write(seq + "\n")

                # ★ NetMHCIIpan ホームディレクトリとバイナリパスを決定
                root = pathlib.Path(self._netmhcii_bin)
                if root.is_dir():
                    home_dir = root
                else:
                    home_dir = root.parent

                bin_candidates = [
                    home_dir / "Linux_x86_64" / "bin" / "NetMHCIIpan-4.3",
                    home_dir / "Linux_x86_64" / "bin" / "NetMHCIIpan",
                    root,  # 最後の手段: 指定パスをそのまま使う
                ]
                bin_path = None
                for cand in bin_candidates:
                    if cand.is_file():
                        bin_path = cand
                        break
                if bin_path is None:
                    raise FileNotFoundError(f"NetMHCIIpan binary not found under {home_dir}")

                cmd = [
                    str(bin_path),
                    "-f", str(fasta_path),
                    "-a", ",".join(self._netmhcii_alleles),
                    "-length", "15",
                    "-xls",
                    "-xlsfile", str(out_path),
                ]
                env = os.environ.copy()
                # ラッパスクリプトが通常設定する NETMHCIIpan を明示的に付与
                env.setdefault("NETMHCIIpan", str(home_dir))

                subprocess.run(
                    cmd,
                    check=True,
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.DEVNULL,
                    env=env,
                )

                # ★ デバッグ: ファイルが本当に出来ているか
                print(f"[MHC DEBUG] out_path={out_path}, exists={out_path.exists()}")

                if not out_path.exists():
                    return 0.0

                with out_path.open() as f:
                    lines = [ln.strip() for ln in f if ln.strip()]

            # コメント行 (#...) を除外
            data_lines = [ln for ln in lines if not ln.startswith("#")]
            if not data_lines:
                return 0.0

            # ★ ヘッダ行を探す: "Rank" を含む行を列名行とみなす
            header: list[str] | None = None
            header_line_idx: int | None = None
            for idx, ln in enumerate(data_lines):
                cols = ln.split()
                if any("Rank" in col for col in cols):
                    header = cols
                    header_line_idx = idx
                    break

            if header is None or header_line_idx is None:
                # これまで通り最初の行もログしておく
                print(f"[MHC DEBUG] header line with 'Rank' not found; first line={data_lines[0].split()}")
                return 0.0

            # ★ デバッグ: ヘッダ行の中身を確認
            print(f"[MHC DEBUG] header={header}")

            # ヘッダ行より後をデータ本体として扱う
            data_lines = data_lines[header_line_idx + 1:]

            # ★ すべての Rank 列インデックスを取得（複数アリル分）
            rank_indices: list[int] = []
            for i, name in enumerate(header):
                if "Rank" in name:
                    rank_indices.append(i)

            if not rank_indices:
                return 0.0

            # Rank の生値を拾う（全アリル・全ペプチド）
            all_ranks: list[float] = []
            for ln in data_lines:
                cols = ln.split()
                for idx in rank_indices:
                    if idx >= len(cols):
                        continue
                    try:
                        r = float(cols[idx])
                    except ValueError:
                        continue
                    all_ranks.append(r)

            all_ranks_sorted = sorted(all_ranks)
            print(
                f"[MHC DEBUG2] {getattr(node, 'name', '?')} "
                f"n(r<=2)={sum(r<=2 for r in all_ranks_sorted)}, "
                f"n(r<=10)={sum(r<=10 for r in all_ranks_sorted)}, "
                f"top10={all_ranks_sorted[:10]}"
            )

            # ★ 全 Rank に対する binder 負荷を計算し、exp(-alpha * load) でスコア化
            N_total = len(all_ranks_sorted)
            if N_total == 0:
                # 何も予測できていない＝とりあえず安全寄りに扱う
                return 1.0

            strong = sum(r <= 2.0 for r in all_ranks_sorted)
            weak   = sum((2.0 < r <= 10.0) for r in all_ranks_sorted)

            # strong を 1.0, weak を 0.5 の重みで数える
            load = (1.0 * strong + 0.5 * weak) / float(N_total)   # 0〜1

            # load が 0 なら 1.0, load が大きいほど 0 に近づくように exp で変換
            alpha = 12.0
            score = math.exp(-alpha * load)

            return float(max(0.0, min(1.0, score)))
        except Exception as e:
            print(f"[MHC] _mhc_01 failed: {e}")
            return 0.0

    # ---------- AGGRESCAN スコア (0-1) ----------
    def _aggrescan_na4vss_pair_01(self, node) -> float:
        # 無効なら 0.0（w=0 なら 0**0 で中立）
        if self.w_aggrescan <= 0.0:
            return 0.0

        vh = (getattr(node, "heavy_seq", "") or "").strip().upper()
        vl = (getattr(node, "light_seq", "") or "").strip().upper()
        if not vh or not vl:
            return 0.5

        key = hashlib.sha1(f"{vh}|{vl}".encode()).hexdigest()[:16]
        if key in self._aggrescan_cache:
            return float(self._aggrescan_cache[key])

        try:
            na4vss_h = _aggrescan_na4vss(vh)
            na4vss_l = _aggrescan_na4vss(vl)
            na4vss_pair = ((len(vh) * na4vss_h) + (len(vl) * na4vss_l)) / float(len(vh) + len(vl))

            if self._aggrescan_parent_h is not None and self._aggrescan_parent_pair is not None:
                # VH-primary: start_mouse（parental）を 0.5 に置いた相対スコア
                x_h = (self._aggrescan_parent_h - na4vss_h) / max(self._aggrescan_h_half_gap, 1e-6)
                score_h = 1.0 / (1.0 + math.exp(-x_h))

                # pair は最適化対象ではなく guardrail：start_mouse より悪化したときだけ減点
                delta_pair = na4vss_pair - self._aggrescan_parent_pair
                if delta_pair <= 0.0:
                    pair_guard = 1.0
                else:
                    pair_guard = math.exp(
                        -math.log(2.0) * delta_pair / max(self._aggrescan_pair_guard_half_gap, 1e-6)
                    )

                score = score_h * pair_guard
            else:
                # start_mouse が無い場合は従来の fixed-anchor Na4vSS_pair にフォールバック
                x = (self._aggrescan_midpoint - na4vss_pair) / max(self._aggrescan_half_gap, 1e-6)
                score = 1.0 / (1.0 + math.exp(-x))

            eps = 1e-6
            score = float(max(eps, min(1.0 - eps, score)))
        except Exception as e:
            print(f"[AGGRESCAN] _aggrescan_na4vss_pair_01 failed: {e}")
            score = 0.5

        self._aggrescan_cache[key] = float(score)
        return float(score)

    # ---------- 直接呼び出し用 ----------
    def __call__(self, node) -> float:
        vals = [fn(node) for fn in self.objective_functions()]
        return self.reward_from_objective_values(vals)
