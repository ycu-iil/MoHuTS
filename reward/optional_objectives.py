"""Optional scoring adapters used by historical configurations and the smoke test.

The four-objective example gives these adapters zero weight. Sapiens scoring
is separate from Sapiens mutation proposals in transition/biophi_mutation.py.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import pathlib
import re
import subprocess
import tempfile

from .lap_reward import LapReward01
from .rosetta_interface_reward import RosettaInterfaceReward01
from .tap_reward import TapReward01

_SAPIENS_PATH = pathlib.Path(__file__).with_name("sapiens_mu_sigma.json")
with _SAPIENS_PATH.open() as fp:
    _s_conf = json.load(fp)
_SAPIENS_MU = float(_s_conf["mu"])
_SAPIENS_SIG = max(float(_s_conf["sigma"]), 0.0002)


class OptionalObjectivesMixin:
    """Implement the six optional columns in the ChemTSv3 reward vector."""

    def _init_optional_objectives(
        self,
        humatch_bin: str | None,
        netmhcii_bin: str | None,
        netmhcii_alleles: list[str] | None,
        rosetta_args: dict | None,
    ) -> None:
        self._humatch_bin = humatch_bin or os.environ.get("HUMATCH_BIN")
        self._humatch_cache: dict[str, float] = {}
        self._humatch_debug_dumped: set[str] = set()
        self._tap_reward: TapReward01 | None = None
        self._lap_reward: LapReward01 | None = None

        self._rosetta_reward: RosettaInterfaceReward01 | None = None

        self._netmhcii_bin = netmhcii_bin
        default_alleles = [
            "DRB1_0101",
            "DRB1_0301",
            "DRB1_0401",
            "DRB1_0701",
            "DRB1_0801",
            "DRB1_1101",
            "DRB1_1301",
            "DRB1_1501",
        ]
        self._netmhcii_alleles = netmhcii_alleles or default_alleles

        if self.w_tap > 0.0:
            if not self._ab2_enable:
                print("[TAP] w_tap > 0.0 but AB2 is disabled. Disabling TAP reward.")
                self.w_tap = 0.0
            else:
                try:
                    self._tap_reward = TapReward01()
                    print(f"[TAP] enable: w_tap={self.w_tap}")
                except Exception as e:
                    print(f"[TAP] init failed -> TAP reward disabled: {e}")
                    self._tap_reward = None
                    self.w_tap = 0.0

        if self.w_lap > 0.0:
            if not self._ab2_enable:
                print("[LAP] w_lap > 0.0 but AB2 is disabled. Disabling LAP reward.")
                self.w_lap = 0.0
            else:
                try:
                    self._lap_reward = LapReward01()
                    print(f"[LAP] enable: w_lap={self.w_lap}")
                except Exception as e:
                    print(f"[LAP] init failed -> LAP reward disabled: {e}")
                    self._lap_reward = None
                    self.w_lap = 0.0

        if self.w_rosetta > 0.0:
            if not self._ab2_enable:
                print("[RosettaIA] w_rosetta > 0.0 but AB2 is disabled. Disabling Rosetta reward.")
                self.w_rosetta = 0.0
            elif not rosetta_args:
                print(
                    "[RosettaIA] w_rosetta > 0.0 but rosetta_args not provided. Disabling Rosetta reward."
                )
                self.w_rosetta = 0.0
            else:
                try:
                    self._rosetta_reward = RosettaInterfaceReward01(**rosetta_args)
                    print(f"[RosettaIA] enable: w_rosetta={self.w_rosetta}")
                except Exception as e:
                    print(f"[RosettaIA] init failed -> Rosetta reward disabled: {e}")
                    self._rosetta_reward = None
                    self.w_rosetta = 0.0

    def _sapiens_01(self, node) -> float:
        if self.w_sapiens <= 0.0:
            return 0.0
        try:
            _ = self._get_or_create_ab2_model(node)

        except Exception:
            pass

        raw = self._bio_phi._sapiens_mean(node)
        z = (raw - _SAPIENS_MU) / _SAPIENS_SIG
        return 1.0 / (1.0 + math.exp(-z))

    def _humatch_hl_01(self, node) -> float:
        if self.w_humatch <= 0.0:
            return 0.0

        vh = getattr(node, "heavy_seq", "") or ""
        vl = getattr(node, "light_seq", "") or ""
        if not vh or not vl:
            return 0.5

        if not self._humatch_bin:
            print("[Humatch] HUMATCH_BIN not set. Returning 0.5")
            return 0.5

        def _env_true(name: str, default: str = "0") -> bool:
            v = os.environ.get(name, default)
            v = (v or "").strip().lower()
            return v in ("1", "true", "yes", "y", "on")

        dbg = _env_true("HUMATCH_DEBUG", "0")
        dbg_dir = (os.environ.get("HUMATCH_DEBUG_DIR", "") or "").strip()
        dbg_dump_all = _env_true("HUMATCH_DEBUG_DUMP_ALL", "0")
        dbg_write_seq = _env_true("HUMATCH_DEBUG_WRITE_SEQ", "0")

        key = hashlib.sha1(f"{vh}|{vl}".encode()).hexdigest()[:16]

        if dbg:
            allowed = set("ACDEFGHIKLMNPQRSTVWY")
            bad_h = sorted(set(vh) - allowed)
            bad_l = sorted(set(vl) - allowed)

            dh = None
            dl = None
            if self._start_mouse_vh and len(self._start_mouse_vh) == len(vh):
                dh = sum(1 for a, b in zip(self._start_mouse_vh, vh) if a != b)
            if self._start_mouse_vl and len(self._start_mouse_vl) == len(vl):
                dl = sum(1 for a, b in zip(self._start_mouse_vl, vl) if a != b)

            node_name = getattr(node, "name", None) or getattr(node, "id", None) or "?"
            vh_fp = hashlib.sha1(vh.encode()).hexdigest()[:10]
            vl_fp = hashlib.sha1(vl.encode()).hexdigest()[:10]
            print(
                f"[Humatch DBG2] node={node_name} key={key} bin={self._humatch_bin} "
                f"VH(len={len(vh)}, sha1={vh_fp}, d0={dh}, bad={bad_h}, head='{vh[:12]}', tail='{vh[-12:]}') "
                f"VL(len={len(vl)}, sha1={vl_fp}, d0={dl}, bad={bad_l}, head='{vl[:12]}', tail='{vl[-12:]}')"
            )

        if key in self._humatch_cache:
            if dbg:
                print(f"[Humatch DBG2] cache_hit key={key} score={self._humatch_cache[key]:.6f}")
            return float(self._humatch_cache[key])

        env = os.environ.copy()

        env["CUDA_VISIBLE_DEVICES"] = ""
        env.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")

        try:
            import csv as _csv
            import io as _io

            csv_text = ""
            sum_h = None
            sum_l = None
            score = None

            with tempfile.TemporaryDirectory() as tmpdir:
                tmpdir_path = pathlib.Path(tmpdir)
                out_csv = tmpdir_path / f"humatch_{key}.csv"

                cmd = [self._humatch_bin, "-H", vh, "-L", vl, "-o", str(out_csv)]

                res = subprocess.run(
                    cmd,
                    check=True,
                    capture_output=True,
                    text=True,
                    env=env,
                    timeout=60,
                )
                txt = (res.stdout or "") + "\n" + (res.stderr or "")

                csv_path = out_csv if out_csv.exists() else None
                if csv_path is None:
                    cands = list(tmpdir_path.glob("*.csv"))
                    if cands:
                        cands.sort(key=lambda p: p.stat().st_mtime)
                        csv_path = cands[-1]

                if csv_path is None or (not csv_path.exists()):
                    raise RuntimeError(
                        "Humatch output CSV not found (Humatch did not write -o output)."
                    )

                csv_text = csv_path.read_text()

            reader = _csv.DictReader(_io.StringIO(csv_text))
            row = next(reader, None)
            if not row:
                raise RuntimeError("Humatch output CSV is empty (no rows).")

            row_lc = {(k or "").strip().lower(): (v or "").strip() for k, v in row.items()}

            hv_cols = sorted([k for k in row_lc.keys() if re.fullmatch(r"hv[1-7]", k)])

            lv_cols = sorted([k for k in row_lc.keys() if re.fullmatch(r"(kv|lv)\d+", k)])

            def _to_float(v: str) -> float | None:
                try:
                    x = float(v)
                except Exception:
                    return None
                if not math.isfinite(x):
                    return None
                return x

            def _sum_cols(cols: list[str]) -> float | None:
                if not cols:
                    return None
                s = 0.0
                ok = 0
                for kcol in cols:
                    x = _to_float(row_lc.get(kcol, ""))
                    if x is None:
                        continue
                    s += x
                    ok += 1
                if ok == 0:
                    return None
                return s

            sum_h = _sum_cols(hv_cols)
            sum_l = _sum_cols(lv_cols)

            if (sum_h is None) and (sum_l is None):
                raise RuntimeError(
                    f"Humatch CSV does not contain hv1..hv7 nor kv*/lv* probability columns. "
                    f"header={list(row.keys())[:50]}"
                )
            elif (sum_h is not None) and (sum_l is not None):
                score = math.sqrt(max(0.0, float(sum_h)) * max(0.0, float(sum_l)))
            elif sum_h is not None:
                score = sum_h
            else:
                score = sum_l

            score = float(max(0.0, min(1.0, score)))

            if dbg:
                print(
                    f"[Humatch DBG] key={key} "
                    f"sum_hv(1..7)={(-1.0 if sum_h is None else sum_h):.6f} "
                    f"sum_lv(kv*/lv*)={(-1.0 if sum_l is None else sum_l):.6f} "
                    f"HL={score:.6f} "
                    f"cols(hv={len(hv_cols)}, lv={len(lv_cols)})"
                )

            if dbg_dir:
                try:
                    dump_this = dbg_dump_all or (score == 0.0)
                    if dump_this and (key not in self._humatch_debug_dumped):
                        out_dir = pathlib.Path(dbg_dir)
                        out_dir.mkdir(parents=True, exist_ok=True)
                        out_path = out_dir / f"humatch_{key}.txt"
                        with out_path.open("w") as fp:
                            fp.write(f"key={key}\n")
                            fp.write(f"bin={self._humatch_bin}\n")
                            fp.write(f"cmd={self._humatch_bin} -H <VH> -L <VL> -o <OUT_CSV>\n")
                            fp.write(f"VH_len={len(vh)} VH_head={vh[:24]} VH_tail={vh[-24:]}\n")
                            fp.write(f"VL_len={len(vl)} VL_head={vl[:24]} VL_tail={vl[-24:]}\n")
                            if dbg_write_seq:
                                fp.write(f"VH={vh}\n")
                                fp.write(f"VL={vl}\n")
                            fp.write("\n---- HUMATCH STDOUT/STDERR ----\n")
                            fp.write(txt)
                            fp.write("\n\n---- HUMATCH CSV ----\n")
                            fp.write(csv_text)
                        self._humatch_debug_dumped.add(key)
                        if dbg:
                            print(f"[Humatch DBG2] dumped -> {out_path}")
                except Exception as _e:
                    if dbg:
                        print(f"[Humatch DBG2] dump failed: {_e}")

        except Exception as e:
            if dbg:
                print(f"[Humatch DBG2] scoring failed: {e}")
            else:
                print(f"[Humatch] scoring failed: {e}")
            score = 0.5

        self._humatch_cache[key] = float(score)
        return float(score)

    def _tap_01(self, node) -> float:
        if self.w_tap <= 0.0 or self._tap_reward is None:
            return 0.0
        m = self._get_or_create_ab2_model(node)
        if m is None:
            return 0.0
        try:
            score = float(self._tap_reward.score_01(node, m))
            return max(0.0, min(1.0, score))
        except Exception as e:
            print(f"[TAP] score_01 failed: {e}")
            return 0.0

    def _lap_01(self, node) -> float:
        if self.w_lap <= 0.0 or self._lap_reward is None:
            return 0.0
        m = self._get_or_create_ab2_model(node)
        if m is None:
            return 0.0
        try:
            score = float(self._lap_reward.score_01(node, m))
            return max(0.0, min(1.0, score))
        except Exception as e:
            print(f"[LAP] score_01 failed: {e}")
            return 0.0

    def _rosetta_01(self, node) -> float:
        if self.w_rosetta <= 0.0 or self._rosetta_reward is None:
            return 0.0

        m = self._get_or_create_ab2_model(node)
        if m is None:
            return 0.5

        vh = getattr(node, "heavy_seq", "") or ""
        vl = getattr(node, "light_seq", "") or ""
        if not vh or not vl:
            return 0.5

        try:
            sibs = getattr(node, "siblings", None)
            if (
                sibs
                and hasattr(self._rosetta_reward, "prefetch_from_ab2_models")
                and self._ab2 is not None
            ):
                ro_cache = getattr(self._rosetta_reward, "_cache", {})
                force = bool(getattr(self._rosetta_reward, "force", False))

                items = []

                k_self = hashlib.sha1(f"{vh}|{vl}".encode()).hexdigest()[:16]
                if force or (k_self not in ro_cache):
                    items.append((vh, vl, m))

                for skey in sibs:
                    if not isinstance(skey, str) or "|" not in skey:
                        continue
                    svh, svl = skey.split("|", 1)
                    if not svh or not svl:
                        continue
                    if svh == vh and svl == vl:
                        continue

                    k = hashlib.sha1(f"{svh}|{svl}".encode()).hexdigest()[:16]
                    if (not force) and (k in ro_cache):
                        continue

                    try:
                        m_s = self._ab2.predict({"H": svh, "L": svl})
                    except Exception:
                        continue

                    items.append((svh, svl, m_s))

                if items:
                    self._rosetta_reward.prefetch_from_ab2_models(items)

        except Exception as e:
            print(f"[RosettaIA] siblings prefetch failed: {e}")

        try:
            score = float(self._rosetta_reward.score01_from_ab2_model(vh, vl, m))

            eps = 1e-6
            return float(max(eps, min(1.0 - eps, score)))
        except Exception as e:
            print(f"[RosettaIA] score01_from_ab2_model failed: {e}")
            return 0.5

    def _mhc_01(self, node) -> float:
        """Score NetMHCIIpan ranks as exp(-12 * weighted binder fraction).

        Ranks <= 2 contribute 1; ranks in (2, 10] contribute 0.5."""

        if self.w_mhc <= 0.0 or not self._netmhcii_bin:
            return 0.0

        vh = getattr(node, "heavy_seq", "") or ""
        vl = getattr(node, "light_seq", "") or ""
        seq = vh + vl
        if not seq:
            return 0.0

        try:
            with tempfile.TemporaryDirectory() as tmpdir:
                tmpdir_path = pathlib.Path(tmpdir)
                fasta_path = tmpdir_path / "netmhc_input.fa"
                out_path = tmpdir_path / "netmhc_out.xls"

                with fasta_path.open("w") as f:
                    f.write(">seq\n")
                    f.write(seq + "\n")

                root = pathlib.Path(self._netmhcii_bin)
                if root.is_dir():
                    home_dir = root
                else:
                    home_dir = root.parent

                bin_candidates = [
                    home_dir / "Linux_x86_64" / "bin" / "NetMHCIIpan-4.3",
                    home_dir / "Linux_x86_64" / "bin" / "NetMHCIIpan",
                    root,
                ]
                bin_path = None
                for cand in bin_candidates:
                    if cand.is_file():
                        bin_path = cand
                        break
                if bin_path is None:
                    raise FileNotFoundError(f"NetMHCIIpan binary not found under {home_dir}")

                cmd = [
                    str(bin_path),
                    "-f",
                    str(fasta_path),
                    "-a",
                    ",".join(self._netmhcii_alleles),
                    "-length",
                    "15",
                    "-xls",
                    "-xlsfile",
                    str(out_path),
                ]
                env = os.environ.copy()

                env.setdefault("NETMHCIIpan", str(home_dir))

                subprocess.run(
                    cmd,
                    check=True,
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.DEVNULL,
                    env=env,
                )

                print(f"[MHC DEBUG] out_path={out_path}, exists={out_path.exists()}")

                if not out_path.exists():
                    return 0.0

                with out_path.open() as f:
                    lines = [ln.strip() for ln in f if ln.strip()]

            data_lines = [ln for ln in lines if not ln.startswith("#")]
            if not data_lines:
                return 0.0

            header: list[str] | None = None
            header_line_idx: int | None = None
            for idx, ln in enumerate(data_lines):
                cols = ln.split()
                if any("Rank" in col for col in cols):
                    header = cols
                    header_line_idx = idx
                    break

            if header is None or header_line_idx is None:
                print(
                    f"[MHC DEBUG] header line with 'Rank' not found; first line={data_lines[0].split()}"
                )
                return 0.0

            print(f"[MHC DEBUG] header={header}")

            data_lines = data_lines[header_line_idx + 1 :]

            rank_indices: list[int] = []
            for i, name in enumerate(header):
                if "Rank" in name:
                    rank_indices.append(i)

            if not rank_indices:
                return 0.0

            all_ranks: list[float] = []
            for ln in data_lines:
                cols = ln.split()
                for idx in rank_indices:
                    if idx >= len(cols):
                        continue
                    try:
                        r = float(cols[idx])
                    except ValueError:
                        continue
                    all_ranks.append(r)

            all_ranks_sorted = sorted(all_ranks)
            print(
                f"[MHC DEBUG2] {getattr(node, 'name', '?')} "
                f"n(r<=2)={sum(r <= 2 for r in all_ranks_sorted)}, "
                f"n(r<=10)={sum(r <= 10 for r in all_ranks_sorted)}, "
                f"top10={all_ranks_sorted[:10]}"
            )

            N_total = len(all_ranks_sorted)
            if N_total == 0:
                return 1.0

            strong = sum(r <= 2.0 for r in all_ranks_sorted)
            weak = sum((2.0 < r <= 10.0) for r in all_ranks_sorted)

            load = (1.0 * strong + 0.5 * weak) / float(N_total)

            alpha = 12.0
            score = math.exp(-alpha * load)

            return float(max(0.0, min(1.0, score)))
        except Exception as e:
            print(f"[MHC] _mhc_01 failed: {e}")
            return 0.0
