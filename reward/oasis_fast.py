from __future__ import annotations
import sqlite3, numpy as np
from functools import lru_cache
from threading import Lock
from pathlib import Path

_lock = Lock()
_conn_single = {}
_subject_cdf_single = {}


def _get_conn(path: str) -> sqlite3.Connection:
    with _lock:
        if path not in _conn_single:
            _conn_single[path] = sqlite3.connect(path, check_same_thread=False)
        return _conn_single[path]


def _prepare_cdf(path: str):
    """Load the precomputed subject CDF once per database."""
    if path in _subject_cdf_single:
        return _subject_cdf_single[path]

    db_path = Path(path)
    cache_path = db_path.with_name(db_path.stem + "_subject_cdf.npz")

    if not cache_path.exists():
        raise RuntimeError(
            f"Precomputed CDF file not found: {cache_path}. "
            "Generate it once beforehand (subject distribution npz)."
        )

    data = np.load(cache_path)
    subj = data["subj"]

    n_total = int(data["n_total"]) if "n_total" in data.files else len(subj)

    _subject_cdf_single[path] = (subj, n_total)
    return _subject_cdf_single[path]


@lru_cache(maxsize=131_072)
def percentile(seq: str, db_path: str) -> float:
    conn = _get_conn(db_path)
    s_val = conn.execute("SELECT subject FROM peptides WHERE peptide=?", (seq,)).fetchone()
    if s_val is None:
        return 0.0

    subj_arr, n_total = _prepare_cdf(db_path)

    rank = np.searchsorted(subj_arr, s_val[0], side="right")
    return 100.0 * rank / n_total
