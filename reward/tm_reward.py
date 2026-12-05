"""AbLang2/LightGBM Tm prediction and calibrated 0-1 study score."""

from __future__ import annotations

import json
import math
import os
import pathlib

import joblib


def _get_ablang2_embedding(heavy_seq: str, light_seq: str):
    try:
        from transition.embedder import get_ablang2_embedding
    except ModuleNotFoundError as e:
        raise ModuleNotFoundError(
            "transition/embedder.py is required when Tm scoring is enabled. "
            "Copy it into the local transition/ directory or set w_tm: 0."
        ) from e
    return get_ablang2_embedding(heavy_seq, light_seq)


class TmReward0to1:
    """Map the predicted Tm to a sigmoid score centered at the calibration mean."""

    _STAT_PATH = pathlib.Path(__file__).with_name("tm_mu_sigma.json")
    try:
        with _STAT_PATH.open() as fp:
            _stats = json.load(fp)
        _mu = float(_stats["mu"])
        _sig = max(float(_stats["sigma"]), 1e-6)
    except FileNotFoundError:
        # These legacy defaults apply only when the calibration file is absent.
        _mu = 70.0
        _sig = 5.0

    def __init__(self, model_path: str):
        if not os.path.isfile(model_path):
            raise FileNotFoundError(f"model_path not found: {model_path}")
        self.model = joblib.load(model_path)

    def __call__(self, node) -> float:
        emb = _get_ablang2_embedding(node.heavy_seq, node.light_seq).reshape(1, -1)
        tm = float(self.model.predict(emb)[0])
        if not hasattr(node, "extra_info"):
            node.extra_info = {}
        node.extra_info["predicted_tm"] = tm
        z = (tm - self._mu) / self._sig
        return 1.0 / (1.0 + math.exp(-z))
