"""ChemTSv3 entry point for the four study objectives and OASis-only ablation."""

from __future__ import annotations

from collections.abc import Callable

from chemtsv3.reward import Reward

from .aggregation import AggregationMixin
from .cdr_rmsd import CDRStructureMixin
from .official_oasis import DEFAULT_MIN_FRACTION_SUBJECTS, OfficialOASisScorer
from .tm_reward import TmReward0to1


class HumannessRewardOfficialOASis01(CDRStructureMixin, AggregationMixin, Reward):
    """Use the same paired OASis identity in both study conditions."""

    def __init__(
        self,
        oasis_db: str,
        oasis_min_fraction_subjects: float = DEFAULT_MIN_FRACTION_SUBJECTS,
        w_oasis: float = 0.4,
        w_tm: float = 0.2,
        w_cdr_rmsd: float = 0.1,
        w_aggrescan: float = 0.3,
        tm_model_path: str | None = None,
        tm_model: str | None = None,
        ab2_enable: bool = False,
        ab2_out_dir: str | None = None,
        ab2_overwrite: bool = False,
        ab2_numbering: str = "imgt",
        start_mouse_vh: str | None = None,
        start_mouse_vl: str | None = None,
        cdr_rmsd_max: float = 5.0,
    ) -> None:
        self.w_oasis = w_oasis
        self.w_tm = w_tm
        self.w_cdr_rmsd = w_cdr_rmsd
        self.w_aggrescan = w_aggrescan

        self._tm_pred = None
        if w_tm > 0.0:
            model_path = tm_model_path or tm_model
            if not model_path:
                raise ValueError("tm_model_path (or tm_model) is required when w_tm > 0.")
            self._tm_pred = TmReward0to1(model_path=model_path)

        self._init_aggregation(start_mouse_vh, start_mouse_vl)
        self._init_structure(
            ab2_enable=ab2_enable,
            ab2_overwrite=ab2_overwrite,
            ab2_numbering=ab2_numbering,
            ab2_out_dir=ab2_out_dir,
            start_mouse_vh=start_mouse_vh,
            start_mouse_vl=start_mouse_vl,
            cdr_rmsd_max=cdr_rmsd_max,
        )
        # A failed reference prediction must never silently reweight the search.
        if w_cdr_rmsd > 0.0 and (
            self.w_cdr_rmsd != w_cdr_rmsd
            or not self._ab2_enable
            or self._start_mouse_cdr_atoms is None
            or self._start_mouse_fr_atom_map is None
        ):
            raise RuntimeError("ABodyBuilder2/CDR-RMSD failed to initialize the parental reference.")
        self._normalize_weights()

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
        """Pool qualifying 9-mer windows across VH and VL, counting repeated positions."""
        if self.w_oasis <= 0.0:
            return 0.0
        return self._official_oasis.score_pair_identity(node.heavy_seq, node.light_seq)

    def _normalize_weights(self) -> None:
        # Preserve the study's left-to-right sum and division order.
        total = self.w_oasis + self.w_tm + self.w_cdr_rmsd + self.w_aggrescan
        if total > 0.0:
            self.w_oasis /= total
            self.w_tm /= total
            self.w_cdr_rmsd /= total
            self.w_aggrescan /= total

    def objective_functions(self) -> list[Callable]:
        # ChemTSv3 uses the method names as CSV headers.
        return [self._oasis_01, self._tm_01, self._cdr_rmsd_01, self._aggrescan_na4vss_pair_01]

    def reward_from_objective_values(self, values: list[float]) -> float:
        """Multiply the four normalized scores raised to their study weights."""
        oasis, tm, cdr, aggregation = values
        return (
            float(oasis) ** self.w_oasis
            * float(tm) ** self.w_tm
            * float(cdr) ** self.w_cdr_rmsd
            * float(aggregation) ** self.w_aggrescan
        )

    def _tm_01(self, node) -> float:
        if self.w_tm <= 0.0 or self._tm_pred is None:
            return 0.0
        return self._tm_pred(node)

    def __call__(self, node) -> float:
        return self.reward_from_objective_values(self.objective_values(node))
