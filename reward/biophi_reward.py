"""Sapiens scoring and the historical peptide-subject OASis metric."""

from chemtsv3.reward import Reward
import sapiens
import os, re


class BioPhiReward(Reward):
    def __init__(self, oasis_db: str, w_sapiens: float = 1.0, w_oasis: float = 0.5):
        self.oasis_db = os.path.expandvars(oasis_db)
        self.w_sapiens = w_sapiens
        self.w_oasis = w_oasis

    def objective_functions(self):
        return [self._sapiens_mean, self._oasis_percentile]

    def reward_from_objective_values(self, vals):
        sap, oas = vals
        return self.w_sapiens * sap + self.w_oasis * oas

    def _sapiens_mean(self, node):
        def _mean_observed_residue_prob(seq: str, chain: str) -> float:
            df = sapiens.predict_scores(seq, chain)
            total, n = 0.0, 0
            L = len(df)
            for i, aa in enumerate(seq):
                if i >= L:
                    break
                aa = aa.upper()
                if aa in df.columns:
                    try:
                        v = float(df.iloc[i][aa])
                    except Exception:
                        continue

                    if v == v:
                        total += v
                        n += 1
            return total / n if n else 0.0

        return (
            _mean_observed_residue_prob(node.heavy_seq, "H")
            + _mean_observed_residue_prob(node.light_seq, "L")
        ) / 2

    _AA = re.compile(r"[^ACDEFGHIKLMNPQRSTVWY]", re.I)

    def _avg_oasis_pct(self, seq: str) -> float:
        seq = self._AA.sub("", seq.upper())
        if len(seq) < 9:
            return 0.0
        total, n = 0.0, 0
        db = self.oasis_db
        try:
            from reward.oasis_fast import percentile
        except ModuleNotFoundError as e:
            raise ModuleNotFoundError(
                "reward/oasis_fast.py is required when OASis scoring is enabled. "
                "Copy it into the local reward/ directory or set w_oasis: 0."
            ) from e
        for i in range(len(seq) - 8):
            total += percentile(seq[i : i + 9], db)
            n += 1
        return total / n if n else 0.0

    def _oasis_percentile(self, node):
        vh = self._avg_oasis_pct(node.heavy_seq)
        vl = self._avg_oasis_pct(node.light_seq)
        return (vh + vl) / 2
