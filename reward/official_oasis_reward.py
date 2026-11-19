"""ChemTSv3 entry point for the four-objective MoHuTS example."""

from __future__ import annotations

from .humanness_tm_reward_01 import HumannessReward01

from .official_oasis import DEFAULT_MIN_FRACTION_SUBJECTS, OfficialOASisScorer


class HumannessRewardOfficialOASis01(HumannessReward01):
    """Score paired OASis identity and combine it with the configured objectives.

    The example YAML supplies the four study weights. Older configurations
    rely on the defaults inherited from HumannessReward01.
    """

    def __init__(
        self,
        oasis_db: str,
        oasis_min_fraction_subjects: float = DEFAULT_MIN_FRACTION_SUBJECTS,
        **kwargs,
    ) -> None:
        weight_defaults = {
            "w_sapiens": 0.4,
            "w_oasis": 0.0,
            "w_humatch": 0.0,
            "w_tm": 0.2,
            "w_cdr_rmsd": 0.4,
            "w_tap": 0.0,
            "w_lap": 0.0,
            "w_mhc": 0.0,
            "w_rosetta": 0.0,
            "w_aggrescan": 0.0,
        }
        requested_weights = {
            name: float(kwargs.get(name, default))
            for name, default in weight_defaults.items()
        }
        requested_total = sum(requested_weights.values())
        expected_weights = {
            name: (value / requested_total if requested_total > 0.0 else value)
            for name, value in requested_weights.items()
        }

        super().__init__(oasis_db=oasis_db, **kwargs)

        # The parent reward can silently disable a failed helper and then
        # renormalize the remaining weights.  That would violate this run's
        # requirement that only OASis change, so make it a hard failure.
        actual_weights = {name: float(getattr(self, name)) for name in weight_defaults}
        changed_weights = {
            name: (expected_weights[name], actual_weights[name])
            for name in weight_defaults
            if abs(expected_weights[name] - actual_weights[name]) > 1e-12
        }
        if changed_weights:
            raise RuntimeError(
                "Non-OASis reward runtime changed configured weights: "
                f"{changed_weights}"
            )
        if requested_weights["w_cdr_rmsd"] > 0.0 and (
            not getattr(self, "_ab2_enable", False)
            or getattr(self, "_start_mouse_cdr_atoms", None) is None
            or getattr(self, "_start_mouse_fr_atom_map", None) is None
        ):
            raise RuntimeError(
                "ABodyBuilder2/CDR-RMSD failed to initialize; refusing a run "
                "that would change a non-OASis objective"
            )

        self._official_oasis = OfficialOASisScorer(
            oasis_db=oasis_db,
            min_fraction_subjects=oasis_min_fraction_subjects,
        )
        denominators = self._official_oasis.subject_denominators
        minimum_counts = self._official_oasis.minimum_subject_counts
        print(
            "[OASis official] reward component=paired relaxed identity; "
            f"threshold={oasis_min_fraction_subjects:.6f}; "
            f"denominators=H:{denominators['H']},L:{denominators['L']}; "
            f"minimum_hits=H:{minimum_counts['H']},L:{minimum_counts['L']}"
        )

    def _oasis_01(self, node) -> float:
        if self.w_oasis <= 0.0:
            return 0.0
        return self._official_oasis.score_pair_identity(
            node.heavy_seq,
            node.light_seq,
        )
