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
    """Map predicted Tm in degrees Celsius to the sigmoid score in Methods §2.5."""

    _STAT_PATH = pathlib.Path(__file__).with_name("tm_mu_sigma.json")

    def __init__(self, model_path: str):
        # Only runs that use Tm require the study calibration. A different
        # midpoint or scale would change the reward for the same prediction.
        try:
            with self._STAT_PATH.open() as fp:
                stats = json.load(fp)
        except FileNotFoundError as exc:
            raise FileNotFoundError(
                f"Missing Tm calibration file: {self._STAT_PATH}. "
                "Restore reward/tm_mu_sigma.json from the repository."
            ) from exc
        self._mu = float(stats["mu"])
        self._sig = max(float(stats["sigma"]), 1e-6)
        if not os.path.isfile(model_path):
            raise FileNotFoundError(f"model_path not found: {model_path}")
        self.model = joblib.load(model_path)

    def __call__(self, node) -> float:
        emb = _get_ablang2_embedding(node.heavy_seq, node.light_seq).reshape(1, -1)
        tm = float(self.model.predict(emb)[0])
        if not hasattr(node, "extra_info"):
            node.extra_info = {}
        node.extra_info["predicted_tm"] = tm
        # The midpoint maps to 0.5. The scale controls how gradually the score rises.
        z = (tm - self._mu) / self._sig
        return 1.0 / (1.0 + math.exp(-z))
