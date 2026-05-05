"""
embedder.py
-----------
VH / VL 配列 → AbLang‑2 480 次元「seqcoding」ベクトルを返す。
両方の戻り値型 (torch.Tensor / np.ndarray) に対応。
"""

from __future__ import annotations
from typing import Literal
from functools import lru_cache
import numpy as np
import torch
import ablang2


def _auto_device() -> Literal["cpu", "cuda"]:
    return "cuda" if torch.cuda.is_available() else "cpu"


@lru_cache(maxsize=1)
def _load_ablang2(model_name: str = "ablang2-paired",
                  device: str | None = None):
    device = device or _auto_device()
    print(f"[embedder] Loading AbLang‑2 '{model_name}' on {device}")
    # device を指定するだけで GPU / CPU を切り替えられる
    mdl = ablang2.pretrained(model_to_use=model_name,
                             random_init=False,
                             ncpu=1,
                             device=device)
    return mdl                     # ← `.to(device)` 行を削除


def _to_numpy(x) -> np.ndarray:
    """torch.Tensor or np.ndarray -> np.ndarray"""
    if torch.is_tensor(x):
        return x.detach().cpu().numpy()
    return np.asarray(x)


def get_ablang2_embedding(vh: str,
                          vl: str,
                          model_name: str = "ablang2-paired",
                          device: str | None = None) -> np.ndarray:
    """
    Returns
    -------
    np.ndarray, shape=(480,), dtype=float32
    """
    ablang = _load_ablang2(model_name, device)

    seq_batch = [[vh, vl]]            # 必ず [[VH, VL]] で渡す
    with torch.no_grad():
        vec = ablang(seq_batch, mode="seqcoding")   # (1, 480)

    return _to_numpy(vec).squeeze(0).astype(np.float32)
