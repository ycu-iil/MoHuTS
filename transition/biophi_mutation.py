# transition/biophi_mutation.py
# BioPhi（Sapiens）を用いて、抗体配列に 1 アミノ酸の点突然変異を提案するための Transition クラス。
# ・Sapiens のスコアから「悪そうな位置」を選び
# ・その位置で別のアミノ酸に置き換えた候補ノードを生成する
# という役割を担う。

from chemtsv3.transition import Transition
from node.antibody_node import AntibodyNode
import sapiens
import pandas as pd
import re
from typing import Optional, Set
from abnumber.chain import Chain as AbChain  # ← 追加

# Sapiens の出力カラムとして扱う標準 20 アミノ酸（ワンレター表記）
AA20 = "ACDEFGHIKLMNPQRSTVWY"


def _imgt_major(label) -> Optional[int]:
    """
    Position.format() が 'H27', 'L112.1', 'H27A' などを返す想定。
    文字列中の最初の数字列を整数として返す。見つからなければ None。
    """
    # label（例: 'H27', 'L112.1' など）から「数字だけ」を抜き出すための正規表現
    # (\d+) は 1 桁以上の連続した数字にマッチする
    m = re.search(r"(\d+)", str(label))
    # 数字列が見つかった場合は int に変換して返し、見つからない場合は None を返す
    return int(m.group(1)) if m else None


def _is_imgt_cdr(label) -> bool:
    """
    IMGT 定義（再配列）：CDR1=27–38, CDR2=56–65, CDR3=105–117 を inclusive で判定。
    'H27A' や 'L112.1' は整数部で評価（27, 112 として扱う）。
    """
    # label から主要な番号部（整数）を取り出す
    n = _imgt_major(label)
    # n が取得できない場合は CDR と判定しない（False）
    # n が取得できた場合、その番号が IMGT 定義の CDR1 / CDR2 / CDR3 の範囲内にあるか判定
    return n is not None and ((27 <= n <= 38) or (56 <= n <= 65) or (105 <= n <= 117))


def _is_kabat_cdr(label) -> bool:
    """
    Kabat 定義で CDR を判定（フレームワークのみ変異させるための除外用）。
    - Heavy(H): CDR1=31–35, CDR2=50–65, CDR3=95–102
    - Light(L/K): CDR1=24–34, CDR2=50–56, CDR3=89–97
    'H35A' などの挿入は整数部で評価（35 として扱う）。
    """
    if label is None:
        return False
    n = _imgt_major(label)
    if n is None:
        return False

    s = str(label)
    chain = s[0].upper() if s else ""

    if chain == "H":
        return ((31 <= n <= 35) or (50 <= n <= 65) or (95 <= n <= 102))
    else:
        # L でも K でも（= H 以外）light 扱い
        return ((24 <= n <= 34) or (50 <= n <= 56) or (89 <= n <= 97))


class BioPhiMutationTransition(Transition):
    # ────────── ① 既存引数はそのまま（後方互換） ──────────
    def __init__(self,
                 top_k: int = 5,
                 mutate_chains: tuple[str, ...] = ("H", "L"),
                 logger=None) -> None:
        # top_k:
        #   置換候補とする「スコアの悪い位置」の個数。
        #   各鎖（H, L）ごとに、現在残基のスコアが低い順に top_k 箇所を選ぶ。
        self.top_k = top_k

        # mutate_chains:
        #   変異を許可する鎖の種類。
        #   デフォルト ("H", "L") で重鎖・軽鎖の両方を対象にする。
        #   例: ("H",) とすれば重鎖のみを変異させる、といった使い方ができる。
        self.mutate_chains = tuple(mutate_chains)
        super().__init__(logger=logger)
    # ─────────────────────────────────────────────────────────

    def next_nodes(self, node: AntibodyNode):
        """ChemTSv3 transition API: return child Node objects.

        The old helper ``transitions_with_probs`` is kept for compatibility, but
        ChemTSv3 calls ``next_nodes``.
        """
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
        # 生成した変異候補（action, new_node, weight）を格納するリスト
        cands = []

        # mutate_chains に指定された各鎖（"H" または "L"）ごとに処理
        for chain in self.mutate_chains:
            # 対象とするアミノ酸配列を取得
            # chain == "H" のとき heavy_seq、それ以外（"L" 想定）のとき light_seq を用いる
            seq = node.heavy_seq if chain == "H" else node.light_seq
            seqlen = len(seq)

            print(f"[DEBUG biophi_mutation] chain={chain}, seqlen={seqlen}")

            # Sapiens: 位置×20AA のスコア表（DataFrame 前提に統一）
            #   predict_scores は、各位置 × 各アミノ酸についてスコア（対数尤度など）を返す想定
            scores = sapiens.predict_scores(seq=seq, chain_type=chain)
            if not isinstance(scores, pd.DataFrame):
                # 返り値が DataFrame でなかった場合でも扱えるように、強制的に DataFrame 化
                scores = pd.DataFrame(scores)

            print(
                "[DEBUG biophi_mutation] "
                f"chain={chain}, scores shape={scores.shape}, "
                f"columns={list(scores.columns)}"
            )

            # 利用可能な標準 20AA 列だけ使う（保険）
            #   Sapiens の出力カラムから、AA20 に含まれるアミノ酸だけを抽出する
            available_cols = [aa for aa in AA20 if aa in scores.columns]
            if not available_cols:
                # 想定外で 20AA のどれもカラムに存在しない場合は、この鎖の処理をスキップ
                print(
                    f"[DEBUG biophi_mutation] chain={chain}: "
                    "no available AA20 columns in scores, skip this chain"
                )
                continue

            # ★ Kabat 番号（Position）を配列順で取得
            #   abnumber の AbChain を使って、配列の各位置に対応する Kabat Position を得る
            try:
                positions = list(
                    AbChain(sequence=seq, scheme="kabat", cdr_definition="kabat", use_anarcii=True).positions
                )
                # 先頭数個だけ index と Kabat ラベルを表示（番号付け確認用）
                debug_labels = []
                for i, pos in enumerate(positions[:10]):
                    debug_labels.append((i, pos.format() if pos is not None else None))
                print(
                    f"[DEBUG biophi_mutation] chain={chain} "
                    f"first positions (index, Kabat): {debug_labels}"
                )
            except Exception as e:
                # まれにアラインできない場合は CDR 除外が効かないが、落とさない
                #   アライン失敗時は、各位置の Position 情報を None にして進める
                print(
                    f"[DEBUG biophi_mutation] chain={chain}: "
                    f"AbChain alignment failed: {e}"
                )
                positions = [None] * seqlen

            # スコア表の行数と配列長のうち短い方を上限として扱う
            #   （理論上は同じ長さだが、安全のため）
            L = min(seqlen, len(scores))
            print(f"[DEBUG biophi_mutation] chain={chain} effective length L={L}")

            # “現在残基のスコア”が低い位置から top_k を選ぶ
            cur_scores = []  # 各候補位置における「現在残基」のスコア
            cur_index = []   # cur_scores に対応する配列インデックス

            for p in range(L):
                # Kabat 定義の CDR は候補から除外（= フレームワークのみ変異）
                label = positions[p].format() if positions[p] is not None else None
                in_cdr = _is_kabat_cdr(label) if label is not None else False
                if in_cdr:
                    continue

                cur_aa = seq[p]  # 現在の配列におけるアミノ酸（元の残基）
                if cur_aa not in scores.columns:
                    # スコア表に現在残基のカラムが存在しない場合は評価不可なのでスキップ
                    continue

                # scores.iloc[p][cur_aa] : 位置 p における「現在残基」のスコア
                cur_scores.append(float(scores.iloc[p][cur_aa]))
                cur_index.append(p)

            if not cur_index:
                # 評価対象となる位置が 1 つもなかった場合、この鎖からは候補を生成しない
                print(
                    f"[DEBUG biophi_mutation] chain={chain}: "
                    "no eligible positions for mutation after score filtering"
                )
                continue

            # 最初のいくつかの候補位置について、index / Kabat / 現在残基スコアを確認
            debug_pos_info = []
            for idx, score in list(zip(cur_index, cur_scores))[:10]:
                label = positions[idx].format() if positions[idx] is not None else None
                debug_pos_info.append((idx, label, score))
            print(
                f"[DEBUG biophi_mutation] chain={chain} "
                f"first eligible positions (idx, Kabat, cur_score): {debug_pos_info}"
            )

            # cur_scores（値）を cur_index（インデックス）で Series 化
            cur_series = pd.Series(cur_scores, index=cur_index)

            # スコアが低い順に並べて、その中から top_k 個のインデックスを取得
            #   → 「現在残基のスコアが悪い位置ほど、変異の余地がある」とみなしている
            low_idx = cur_series.sort_values().head(self.top_k).index

            # 選ばれた位置について index / Kabat / 現在残基スコアを出力
            debug_low = []
            for idx in low_idx:
                label = positions[idx].format() if positions[idx] is not None else None
                debug_low.append((idx, label, float(cur_series.loc[idx])))
            print(
                f"[DEBUG biophi_mutation] chain={chain} "
                f"selected low-score positions (idx, Kabat, cur_score): {list(debug_low)}"
            )

            # 選ばれた各位置 p について「どのアミノ酸に置き換えるか」を決め、ノードを生成
            for p in low_idx:
                if not (0 <= p < L):
                    # 念のため配列範囲チェック（通常は不要だが安全のため）
                    print(
                        f"[DEBUG biophi_mutation] chain={chain} idx={p}: "
                        "out of range, skip"
                    )
                    continue

                # CDR を二重チェックして除外（= フレームワークのみ変異）
                label = positions[p].format() if positions[p] is not None else None
                if label is not None and _is_kabat_cdr(label):
                    print(
                        f"[DEBUG biophi_mutation] chain={chain} idx={p} Kabat={label}: "
                        "CDR at second check, skip"
                    )
                    continue

                # その位置の分布から現在残基を除外し、最尤 AA を選ぶ
                #   row: 位置 p における、available_cols（20AA）のスコア行
                row = scores.iloc[p][available_cols]
                cur_aa = seq[p]
                if cur_aa in row.index:
                    # 現在残基は「変異しない」ケースなので、候補から除外
                    row = row.drop(cur_aa)
                if row.empty:
                    # 何らかの理由でスコアが残らなければ、この位置はスキップ
                    print(
                        f"[DEBUG biophi_mutation] chain={chain} idx={p} Kabat={label}: "
                        "row empty after dropping current AA, skip"
                    )
                    continue

                # idxmax(): 最もスコアが高いアミノ酸（＝最尤）を選ぶ
                best_aa = row.idxmax()

                # この位置の AA スコア分布（上位 5 個）を表示（確率分布チェック用途）
                sorted_row = row.sort_values(ascending=False)
                debug_row = sorted_row.head(5)
                print(
                    f"[DEBUG biophi_mutation] chain={chain} idx={p} Kabat={label} "
                    f"cur_aa={cur_aa} -> best_aa={best_aa}"
                )
                print(
                    f"[DEBUG biophi_mutation] chain={chain} idx={p} Kabat={label} "
                    f"AA score top5 (AA: score): {dict(debug_row)}"
                )

                # 置換後配列を組み立て（元コードと同じ分岐）
                #   H 鎖変異の場合: heavy_seq の p 番目だけ best_aa に変えて、light_seq はそのまま
                #   L 鎖変異の場合: light_seq の p 番目だけ best_aa に変えて、heavy_seq はそのまま
                if chain == "H":
                    new_h = seq[:p] + best_aa + seq[p+1:]
                    new_l = node.light_seq
                else:
                    new_h = node.heavy_seq
                    new_l = seq[:p] + best_aa + seq[p+1:]

                # 局所コンテキスト（周辺数残基）を表示して index ずれをチェック
                start = max(p - 3, 0)
                end = min(p + 4, seqlen)
                orig_context = seq[start:end]
                if chain == "H":
                    new_seq_context = new_h[start:end]
                else:
                    new_seq_context = new_l[start:end]
                print(
                    f"[DEBUG biophi_mutation] chain={chain} idx={p} Kabat={label} "
                    f"context '{orig_context}' -> '{new_seq_context}'"
                )

                # 新しい抗体ノードを構築
                #   parent=node      : 親ノードを元のノードに設定（探索木構造のため）
                #   last_action=...  : どの鎖のどの位置をどの AA に変えたかの記録
                new_node = AntibodyNode(new_h, new_l,
                                        parent=node,
                                        last_action=(chain, p, best_aa))

                # 重みは元コード互換で一律（正規化は末尾）
                #   ここでは一旦すべて 1.0 として格納し、あとで等分する
                cands.append(((chain, p, best_aa), new_node, 1.0))

        # 候補が 1 件以上ある場合は、その数で等分した確率を付与
        # 候補が 0 件だった場合は、確率 1.0 の空リストを返す想定（p は使われないが互換のため）
        p = 1 / len(cands) if cands else 1.0  # 0 件対策（互換）

        print(
            f"[DEBUG biophi_mutation] total_candidates={len(cands)}, "
            f"assigned_prob={p}"
        )

        # Transition インターフェースに合わせて
        #   [(action, node, prob), ...] の形で返す
        # action: (chain, 位置 p, 置換先アミノ酸)
        # node  : その変異を適用した AntibodyNode
        # prob  : この変異を選ぶ確率（ここでは一律等分）
        return [(a, n, p) for a, n, _ in cands]
