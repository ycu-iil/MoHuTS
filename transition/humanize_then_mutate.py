"""
HumanizeThenMutate — BioPhi 1.0.11 対応・確定版（KABAT CDR保持）
- humanize_enable=True のとき:
 1手目 : フレームワークを Sapiens ヒト化（ただしKabat CDRは元配列で上書きして保持）
 2手目〜: 1残基置換 (BioPhiMutationTransition)
- humanize_enable=False のとき:
 1手目からヒト化せず、最初から 1残基置換のみ（ネット/DNS不要）
"""

import subprocess, tempfile, os, inspect
from typing import Any, List, Tuple

from transition.biophi_mutation import BioPhiMutationTransition  # 既存どおり
from chemtsv3.node import Node
from abnumber.chain import Chain as AbChain  # 既存どおり

# ---- OASis DB のフルパス。環境変数優先で上書きも可 -------------------------
OASIS_DB = os.getenv(
    "OASIS_DB_PATH", "/data/yoshimura/project/OASis/OASis_9mers_v1.db"
)

# --------------------- ヒト化結果キャッシュ ------------------------------
_HUMANIZE_CACHE: dict[tuple[str, str], tuple[str, str]] = {}

# ---------------------------------------------------------------------------

def _read_two_chains(fa_path: str) -> tuple[str, str]:
    """Sapiens 出力FASTA（humanized.fa）から VH/VL を読む"""
    vh, vl, dest = [], [], None
    with open(fa_path) as f:
        for line in f:
            if line.startswith(">"):
                # >VH / >VL を想定（biophi sapiens の humanized.fa）
                dest = vh if "VH" in line.upper() else vl
            else:
                if dest is not None:
                    dest.append(line.strip())
    return ("".join(vh), "".join(vl))


# ---- Kabat CDR 判定（heavy+light） ----------------------------------------
def _is_kabat_cdr_label(label: str) -> bool:
    """
    AbNumber の position.format() から来るラベル例:
      "H31", "H31A", "L24", "K24", ...
    これを Kabat CDR 範囲で判定する。
      Heavy: 31–35, 50–65, 95–102
      Light: 24–34, 50–56, 89–97  （Kappa 'K' も light 扱い）
    """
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
    """
    orig_seq : ヒト化前（parentalなど）配列
    hum_seq  : Sapiens ヒト化後配列

    Kabat の CDR1/2/3 に当たる “配列インデックス” は orig_seq の残基で hum_seq を上書き。
    """
    try:
        # abnumber のバージョン差で cdr_definition が無い/違うことがあるので保険
        try:
            chain = AbChain(sequence=orig_seq, scheme="kabat", cdr_definition="kabat", use_anarcii=True)
        except TypeError:
            chain = AbChain(sequence=orig_seq, scheme="kabat", use_anarcii=True)

        positions = list(chain.positions)  # orig_seq と同じ長さ想定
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


# ---- siblings を付与する共通関数 ------------------------------------------
def _attach_siblings(transitions: List[Tuple[Any, Node, float]]) -> List[Tuple[Any, Node, float]]:
    """
    transitions (action, child_node, prob) の child_node 全員に
    child_node.siblings = [child.key() ...] をセットする。
    """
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
        # ヒト化を無効化するフラグ（デフォルト True）
        # YAML: transition_args: { humanize_enable: false }
        self.humanize_enable = bool(kw.pop("humanize_enable", True))

        # YAMLを触らずに止めたい時用（最小）
        # 例: MOLGEN_DISABLE_HUMANIZE=1 python run_generate_fasta.py ...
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

    # ---------- 1手目で呼ぶ --------------------------------------------------
    @staticmethod
    def _humanize_cli(vh: str, vl: str) -> tuple[str, str]:
        """Sapiens CLI を実行してヒト化後 VH/VL を返す"""
        key = (vh, vl)
        if key in _HUMANIZE_CACHE:
            return _HUMANIZE_CACHE[key]

        fasta = f">VH\n{vh}\n>VL\n{vl}\n"

        # 入力 FASTA を一時ファイルに
        with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as fp_in:
            fp_in.write(fasta)
            in_path = fp_in.name

        # 出力用一時フォルダ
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

    # ---------- MCTS への遷移定義 -------------------------------------------
    def transitions_with_probs(self, node: Node) -> List[Tuple[Any, Node, float]]:
        # root（単一rootまたはSurrogateNode直下の複数root）を初めて展開する時だけ特別扱い
        node_key = node.key()
        if self._is_initial_antibody_node(node) and node_key not in self._humanized_initial_keys:
            self._humanized_initial_keys.add(node_key)

            # humanize_enable が False なら、biophi を呼ばずに最初から mutation
            if not self.humanize_enable:
                return _attach_siblings(super().transitions_with_probs(node))

            # humanize_enable=True のときだけ、1手目 humanize
            print("[DEBUG Humanize] input heavy:", node.heavy_seq[:50])
            print("[DEBUG Humanize] input light:", node.light_seq[:50])

            hv, lv = self._humanize_cli(node.heavy_seq, node.light_seq)

            # ★ここが修正点：Kabat CDR は元配列で上書きして保持する
            hv = _restore_kabat_cdr(node.heavy_seq, hv)
            lv = _restore_kabat_cdr(node.light_seq, lv)

            print("[DEBUG Humanize] sapiens VH (CDR restored):", hv[:50])
            print("[DEBUG Humanize] sapiens VL (CDR restored):", lv[:50])

            new_node = node.__class__(
                hv, lv, parent=node, last_action="humanize", last_prob=1.0
            )
            return _attach_siblings([("humanize", new_node, 1.0)])

        # 以降は 1残基置換
        return _attach_siblings(super().transitions_with_probs(node))
