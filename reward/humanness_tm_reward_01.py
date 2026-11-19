"""Assemble ChemTSv3 objective values and compute their weighted geometric mean.

The four-objective YAML uses the official OASis subclass. The component order
below is also the on-disk CSV format used by existing runs.
"""

from __future__ import annotations

from collections.abc import Callable

from chemtsv3.reward import Reward

# Analysis scripts also import the original AGGRESCAN helpers from this module.
from .aggregation import (
    AggregationMixin,
    _aggrescan_a4v_profile as _aggrescan_a4v_profile,
    _aggrescan_na4vss as _aggrescan_na4vss,
    _aggrescan_window_size as _aggrescan_window_size,
)
from .biophi_reward import BioPhiReward
from .cdr_rmsd import CDRStructureMixin
from .optional_objectives import OptionalObjectivesMixin
from .tm_reward import TmReward0to1


# ChemTSv3 writes each method name as a CSV column. Preserve this order for
# archived runs, including the zero-valued columns of disabled objectives.
OBJECTIVE_COLUMNS = (
    ("w_sapiens", "_sapiens_01"),
    ("w_oasis", "_oasis_01"),
    ("w_humatch", "_humatch_hl_01"),
    ("w_tm", "_tm_01"),
    ("w_cdr_rmsd", "_cdr_rmsd_01"),
    ("w_tap", "_tap_01"),
    ("w_lap", "_lap_01"),
    ("w_mhc", "_mhc_01"),
    ("w_rosetta", "_rosetta_01"),
    ("w_aggrescan", "_aggrescan_na4vss_pair_01"),
)


class HumannessReward01(CDRStructureMixin, AggregationMixin, OptionalObjectivesMixin, Reward):
    """Combine configured scores. The base class retains the historical OASis metric."""

    def __init__(
        self,
        oasis_db: str,
        w_sapiens: float = 0.4,
        w_oasis: float = 0.0,
        w_tm: float = 0.2,
        w_cdr_rmsd: float = 0.4,
        tm_model: str | None = None,
        tm_model_path: str | None = None,
        ab2_enable: bool = False,
        ab2_out_dir: str | None = None,
        ab2_overwrite: bool = False,
        ab2_numbering: str = "imgt",
        start_mouse_vh: str | None = None,
        start_mouse_vl: str | None = None,
        cdr_rmsd_max: float = 5.0,
        w_tap: float = 0.0,
        w_lap: float = 0.0,
        w_mhc: float = 0.0,
        w_rosetta: float = 0.0,
        rosetta_args: dict | None = None,
        netmhcii_bin: str
        | None = "/data/yoshimura/project/netMHCIIpan/netMHCIIpan-4.3/netMHCIIpan",
        netmhcii_alleles: list[str] | None = None,
        w_humatch: float = 0.0,
        humatch_bin: str | None = None,
        w_aggrescan: float = 0.0,
    ):
        self._bio_phi = BioPhiReward(oasis_db)

        self.w_sapiens = w_sapiens
        self.w_oasis = w_oasis
        self.w_humatch = w_humatch
        self.w_tm = w_tm
        self.w_cdr_rmsd = w_cdr_rmsd
        self.w_tap = w_tap
        self.w_lap = w_lap
        self.w_mhc = w_mhc
        self.w_rosetta = w_rosetta
        self.w_aggrescan = w_aggrescan

        self._tm_pred = None
        if self.w_tm > 0.0:
            tm_model_final = tm_model_path or tm_model
            if tm_model_final is None:
                raise ValueError("tm_model_path (or tm_model) is required when w_tm > 0.")
            self._tm_pred = TmReward0to1(model_path=tm_model_final)


        self._start_mouse_vh = start_mouse_vh or ""
        self._start_mouse_vl = start_mouse_vl or ""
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
        self._init_optional_objectives(humatch_bin, netmhcii_bin, netmhcii_alleles, rosetta_args)
        self._normalize_weights()

    def _normalize_weights(self) -> None:
        # Accumulate in CSV order, as in the original left-to-right sum.
        total = 0.0
        for weight_name, _ in OBJECTIVE_COLUMNS:
            total += getattr(self, weight_name)
        if total > 0.0:
            for weight_name, _ in OBJECTIVE_COLUMNS:
                setattr(self, weight_name, getattr(self, weight_name) / total)
            print(
                "[Reward] Weights normalized (Sapiens/OASis/HumatchHL/Tm/CDR-RMSD/TAP/LAP/MHC/RosettaIA/AGGRESCAN): "
                f"{self.w_sapiens:.2f} / {self.w_oasis:.2f} / "
                f"{self.w_humatch:.2f} / {self.w_tm:.2f} / {self.w_cdr_rmsd:.2f} / "
                f"{self.w_tap:.2f} / {self.w_lap:.2f} / "
                f"{self.w_mhc:.2f} / {self.w_rosetta:.2f} / {self.w_aggrescan:.2f}"
            )

    def objective_functions(self) -> list[Callable]:
        columns = OBJECTIVE_COLUMNS if self.w_aggrescan > 0.0 else OBJECTIVE_COLUMNS[:-1]
        return [getattr(self, method_name) for _, method_name in columns]

    def reward_from_objective_values(self, values: list[float]) -> float:
        """Multiply the scores in CSV order, treating absent trailing values as zero."""
        product = 1.0
        for index, (weight_name, _) in enumerate(OBJECTIVE_COLUMNS):
            score = float(values[index]) if index < len(values) else 0.0
            product *= score ** getattr(self, weight_name)
        return product

    def _oasis_01(self, node) -> float:
        if self.w_oasis <= 0.0:
            return 0.0
        pct = self._bio_phi._oasis_percentile(node)
        return pct / 100.0

    def _tm_01(self, node) -> float:
        if self.w_tm <= 0.0 or self._tm_pred is None:
            return 0.0
        return self._tm_pred(node)

    def __call__(self, node) -> float:
        vals = [fn(node) for fn in self.objective_functions()]
        return self.reward_from_objective_values(vals)
