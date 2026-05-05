"""
tm_reward.py
------------
(1) ThermoStabilityReward
(2) TmReward0to1
"""

from __future__ import annotations
from typing import List, Callable
import os, json, math, joblib, pathlib
import numpy as np


def _get_ablang2_embedding(heavy_seq: str, light_seq: str):
    try:
        from transition.embedder import get_ablang2_embedding
    except ModuleNotFoundError as e:
        raise ModuleNotFoundError(
            "transition/embedder.py is required when Tm scoring is enabled. "
            "Copy it into the local transition/ directory or set w_tm: 0."
        ) from e
    return get_ablang2_embedding(heavy_seq, light_seq)


# ---------------------------------------------------------------------------
# (1) 既存クラス：ThermoStabilityReward
# ---------------------------------------------------------------------------
class ThermoStabilityReward:
    def __init__(self,
                 model_path: str = "/data/yoshimura/project/molgen/transition/ablang2_tm_lgbm.pkl",
                 temp_scaling: tuple[float, float] = (70.0, 5.0)):
        if not os.path.isfile(model_path):
            raise FileNotFoundError(f"model_path not found: {model_path}")
        self.model = joblib.load(model_path)
        self.mu, self.sig = temp_scaling
        print(f"[ThermoStabilityReward] LightGBM loaded ({model_path})")

    def __call__(self, node) -> float:
        emb = _get_ablang2_embedding(node.heavy_seq, node.light_seq).reshape(1, -1)
        tm  = float(self.model.predict(emb)[0])
        if not hasattr(node, "extra_info"):
            node.extra_info = {}
        node.extra_info["predicted_tm"] = tm
        return (tm - self.mu) / self.sig if self.sig else tm

    def objective_functions(self) -> List[Callable[[object], float]]:
        return [self.__call__]

    def reward_from_objective_values(self, vals: List[float]) -> float:
        return vals[0]


# ---------------------------------------------------------------------------
# (2) 新クラス：0‑1 正規化済み Tm スコア
# ---------------------------------------------------------------------------
class TmReward0to1(ThermoStabilityReward):
    _STAT_PATH = pathlib.Path(__file__).with_name("tm_mu_sigma.json")
    try:
        with _STAT_PATH.open() as fp:
            _stats = json.load(fp)
        _mu = float(_stats["mu"])
        _sig = max(float(_stats["sigma"]), 1e-6)
    except FileNotFoundError:
        # Fallback calibration; place reward/tm_mu_sigma.json to override.
        _mu = 70.0
        _sig = 5.0

    def __init__(self,
                 model_path: str = "/data/yoshimura/project/molgen/transition/ablang2_tm_lgbm.pkl"):
        super().__init__(model_path=model_path, temp_scaling=(self._mu, self._sig))

    def __call__(self, node) -> float:
        emb = _get_ablang2_embedding(node.heavy_seq, node.light_seq).reshape(1, -1)
        tm  = float(self.model.predict(emb)[0])
        if not hasattr(node, "extra_info"):
            node.extra_info = {}
        node.extra_info["predicted_tm"] = tm
        z = (tm - self._mu) / self._sig
        return 1.0 / (1.0 + math.exp(-z))          # sigmoid 0‑1

    def objective_functions(self) -> List[Callable[[object], float]]:
        return [self.__call__]

    def reward_from_objective_values(self, vals: List[float]) -> float:
        return vals[0]
