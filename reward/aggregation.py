"""AGGRESCAN residue profiles and the MoHuTS paired-chain aggregation score."""

from __future__ import annotations

import hashlib
import math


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
    """Smooth A3V values and extend the nearest full-window mean to each end."""
    seq = (seq or "").strip().upper()
    if not seq:
        return []

    a3v = [_AGGRESCAN_A3V[aa] for aa in seq]
    window = _aggrescan_window_size(len(seq))
    max_window = len(seq) + 2
    if window > max_window:
        window = max_window if (max_window % 2 == 1) else max_window - 1
        window = max(1, window)

    half = window // 2
    ext = [_AGGRESCAN_NTERM_A3V] + a3v + [_AGGRESCAN_CTERM_A3V]

    first_center = half
    last_center = len(seq) - half + 1

    center_values: dict[int, float] = {}
    for residue_idx in range(first_center, last_center + 1):
        win = ext[residue_idx - half : residue_idx + half + 1]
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
    """Return 100 times the mean of the smoothed residue profile for one chain."""
    profile = _aggrescan_a4v_profile(seq)
    if not profile:
        return 0.0
    return (sum(profile) / float(len(profile))) * 100.0


class AggregationMixin:
    """Score VH aggregation relative to the parent with a length-weighted pair penalty."""

    def _init_aggregation(self, start_mouse_vh: str | None, start_mouse_vl: str | None) -> None:
        self._aggrescan_cache: dict[str, float] = {}

        self._aggrescan_parent_h: float | None = None
        self._aggrescan_parent_pair: float | None = None

        # Methods §2.5 uses separate scales for the VH sigmoid and the increase
        # in paired-chain propensity that halves the penalty factor.
        self._aggrescan_h_half_gap = 5.211315
        self._aggrescan_pair_guard_half_gap = 3.973924

        self._aggrescan_midpoint = 0.295
        self._aggrescan_half_gap = 0.583
        if start_mouse_vh and start_mouse_vl:
            try:
                _parent_h = _aggrescan_na4vss(start_mouse_vh)
                _parent_l = _aggrescan_na4vss(start_mouse_vl)
                _parent_pair = (
                    (len(start_mouse_vh) * _parent_h) + (len(start_mouse_vl) * _parent_l)
                ) / float(len(start_mouse_vh) + len(start_mouse_vl))
                self._aggrescan_parent_h = float(_parent_h)
                self._aggrescan_parent_pair = float(_parent_pair)
            except Exception as e:
                print(f"[AGGRESCAN] failed to initialize parental baseline: {e}")
                self._aggrescan_parent_h = None
                self._aggrescan_parent_pair = None

    def _aggrescan_na4vss_pair_01(self, node) -> float:
        """Reward improved VH propensity and penalize worsening of the VH/VL pair."""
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
                # Equal parental and candidate VH propensities give a score of 0.5.
                x_h = (self._aggrescan_parent_h - na4vss_h) / max(self._aggrescan_h_half_gap, 1e-6)
                score_h = 1.0 / (1.0 + math.exp(-x_h))

                # A lower propensity is favorable. Penalize the VH score only
                # when the length-weighted pair exceeds the parental pair value.
                delta_pair = na4vss_pair - self._aggrescan_parent_pair
                if delta_pair <= 0.0:
                    pair_guard = 1.0
                else:
                    pair_guard = math.exp(
                        -math.log(2.0) * delta_pair / max(self._aggrescan_pair_guard_half_gap, 1e-6)
                    )

                score = score_h * pair_guard
            else:
                # Legacy configurations without a parent use a fixed pair baseline.
                x = (self._aggrescan_midpoint - na4vss_pair) / max(self._aggrescan_half_gap, 1e-6)
                score = 1.0 / (1.0 + math.exp(-x))

            eps = 1e-6
            score = float(max(eps, min(1.0 - eps, score)))
        except Exception as e:
            print(f"[AGGRESCAN] _aggrescan_na4vss_pair_01 failed: {e}")
            score = 0.5

        self._aggrescan_cache[key] = float(score)
        return float(score)
