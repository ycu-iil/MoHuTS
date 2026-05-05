from __future__ import annotations

import os
import math
import time
import shutil
import hashlib
import pathlib
import tempfile
import subprocess
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from typing import Optional, Dict, Tuple, Any, List

# 固定バックボーンでテンプレ複合体PDBを編集するため
from Bio.PDB import PDBParser, PDBIO  # type: ignore


@dataclass
class RosettaIAResult:
    key: str
    dG: float
    dSASA: float
    SC: float
    HB: float
    ddG: Optional[float]
    relax_sec: int
    ia_sec: int
    total_sec: int
    out_dir: str


def _sha1_key(vh: str, vl: str) -> str:
    return hashlib.sha1(f"{vh}|{vl}".encode()).hexdigest()[:16]


def _find_rosetta_db(relax_path: str) -> str:
    # bashでやっていたのと同じロジック
    p = pathlib.Path(relax_path).resolve()
    cand1 = (p.parent / ".." / "database").resolve()
    if (cand1 / "scoring/weights/ref2015.wts").is_file():
        return str(cand1)
    cand2 = (p.parent / ".." / "share" / "rosetta" / "database").resolve()
    if (cand2 / "scoring/weights/ref2015.wts").is_file():
        return str(cand2)
    raise FileNotFoundError("Rosetta DB not found near relax binary")


def _parse_ia_scorefile(path: str) -> Tuple[float, float, float, float]:
    """
    InterfaceAnalyzer の score_only 出力 (ia.sc) から dG_separated 等を読む。
    """
    header: Optional[Dict[str, int]] = None
    last_vals: Optional[Dict[str, float]] = None

    with open(path, "r") as f:
        for line in f:
            if not line.startswith("SCORE:"):
                continue
            parts = line.split()
            # ヘッダ行: SCORE: <col1> <col2> ...
            if header is None and "dG_separated" in parts:
                header = {name: i for i, name in enumerate(parts)}
                continue
            # データ行
            if header is not None and len(parts) >= len(header):

                def get(name: str) -> float:
                    idx = header[name]
                    return float(parts[idx])

                try:
                    last_vals = {
                        "dG_separated": get("dG_separated"),
                        "dSASA_int": get("dSASA_int"),
                        "sc_value": get("sc_value"),
                        "hbonds_int": get("hbonds_int"),
                    }
                except Exception:
                    pass

    if not last_vals:
        raise ValueError(f"Failed to parse IA scorefile: {path}")

    return (
        last_vals["dG_separated"],
        last_vals["dSASA_int"],
        last_vals["sc_value"],
        last_vals["hbonds_int"],
    )


# 1-letter <-> 3-letter
_AA1_TO_AA3: Dict[str, str] = {
    "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE",
    "G": "GLY", "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU",
    "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN", "R": "ARG",
    "S": "SER", "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR",
}
_AA3_TO_AA1: Dict[str, str] = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R",
    "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
}


def _parse_ssbond_line(line: str) -> Optional[Tuple[str, int, str, str, int, str]]:
    """
    PDB SSBOND の固定幅を前提に雑にパースする（最低限）。
    返り値: (chain1, resseq1, icode1, chain2, resseq2, icode2)
    """
    if not line.startswith("SSBOND"):
        return None
    try:
        # PDB spec: chain1 col16, resseq1 col18-21, icode1 col22
        chain1 = (line[15] or " ").strip() or line[15]
        resseq1 = int(line[17:21])
        icode1 = line[21] if len(line) > 21 else " "
        # chain2 col30, resseq2 col32-35, icode2 col36
        chain2 = (line[29] or " ").strip() or line[29]
        resseq2 = int(line[31:35])
        icode2 = line[35] if len(line) > 35 else " "
        return chain1, resseq1, icode1, chain2, resseq2, icode2
    except Exception:
        return None


class RosettaInterfaceReward01:
    """
    (既存) 配列 -> (AB2で抗体PDB) -> (PyMOLで複合体PDB) -> (relax + InterfaceAnalyzer) -> dG

    ★追加(最小): fixed_backbone=True のときは
      配列 -> (テンプレ複合体PDB上で抗体鎖のみ固定バックボーン変異) -> (relax + IA) -> dG

    ★今回の最小修正:
      - fixed_backbone=True のとき PyMOL を必須にしない
      - fixedbb_*_chains (複数チェーン) を追加（ABHL_CG のようなテンプレ用）
      - PDBIO 保存で SSBOND 等のヘッダが落ちるので、テンプレヘッダを保持して出力
        (変異でCysでなくなったS-Sは落とす)
    """

    def __init__(
        self,
        template_pdb: str,
        make_complex_script: str,
        interface: str,
        work_dir: str,
        parental_dG: Optional[float] = None,
        ddg_scale: float = 2.0,
        relax_bin: str = "relax",
        ia_bin: str = "InterfaceAnalyzer",
        pymol_bin: str = "pymol",
        total_threads: int = 1,
        force: bool = False,
        cache_tsv: Optional[str] = None,
        on_fail: str = "neutral",

        # fixed-backbone
        fixed_backbone: bool = False,
        fixedbb_heavy_chain: str = "A",
        fixedbb_light_chain: str = "B",
        fixedbb_heavy_chains: Optional[List[str]] = None,
        fixedbb_light_chains: Optional[List[str]] = None,

        relax_default_repeats: Optional[int] = None,
    ) -> None:
        self.template_pdb = str(template_pdb)
        self.make_complex_script = str(make_complex_script)
        self.interface = str(interface)
        self.work_dir = str(work_dir)
        self.parental_dG = parental_dG
        self.ddg_scale = max(1e-6, float(ddg_scale))
        self.total_threads = int(total_threads)
        self.force = bool(force)
        self.on_fail = str(on_fail)

        self.fixed_backbone = bool(fixed_backbone)

        # 複数チェーン指定がなければ従来の単一指定を使う（後方互換）
        if fixedbb_heavy_chains is None:
            fixedbb_heavy_chains = [fixedbb_heavy_chain]
        if fixedbb_light_chains is None:
            fixedbb_light_chains = [fixedbb_light_chain]

        # normalize
        self.fixedbb_heavy_chains = [str(c).strip() for c in fixedbb_heavy_chains if str(c).strip()]
        self.fixedbb_light_chains = [str(c).strip() for c in fixedbb_light_chains if str(c).strip()]

        self.relax_path = shutil.which(relax_bin) or relax_bin
        self.ia_path = shutil.which(ia_bin) or ia_bin
        self.pymol_path = shutil.which(pymol_bin) or pymol_bin

        if not shutil.which(self.relax_path) and not pathlib.Path(self.relax_path).exists():
            raise FileNotFoundError(f"relax not found: {self.relax_path}")
        if not shutil.which(self.ia_path) and not pathlib.Path(self.ia_path).exists():
            raise FileNotFoundError(f"InterfaceAnalyzer not found: {self.ia_path}")

        # ★最小修正: fixed_backbone=True のときは PyMOL を要求しない
        if not self.fixed_backbone:
            if not shutil.which(self.pymol_path) and not pathlib.Path(self.pymol_path).exists():
                raise FileNotFoundError(f"pymol not found: {self.pymol_path}")

        self.db_path = _find_rosetta_db(self.relax_path)

        wd = pathlib.Path(self.work_dir)
        wd.mkdir(parents=True, exist_ok=True)

        self.cache_tsv = str(cache_tsv) if cache_tsv else str(wd / "rosetta_cache.tsv")
        self._cache: Dict[str, RosettaIAResult] = {}

        self._cache_lock = threading.Lock()
        self._key_locks: Dict[str, threading.Lock] = {}

        self.relax_default_repeats = int(relax_default_repeats) if relax_default_repeats is not None else None

        self._load_cache()

    def _get_key_lock(self, key: str) -> threading.Lock:
        with self._cache_lock:
            lk = self._key_locks.get(key)
            if lk is None:
                lk = threading.Lock()
                self._key_locks[key] = lk
            return lk

    def _default_max_workers(self) -> int:
        try:
            ncpu = len(os.sched_getaffinity(0))
        except Exception:
            ncpu = os.cpu_count() or 1

        thr = max(1, int(self.total_threads))
        return max(1, ncpu // thr)

    def prefetch_from_ab2_models(
        self,
        items: List[Tuple[str, str, Any]],
        max_workers: Optional[int] = None,
    ) -> None:
        """
        (vh, vl, ab2_model) を複数まとめて Rosetta 計算し、cache を埋める。
        fixed_backbone=True の場合でも呼べるが、ab2_model は無視される（API互換維持のため）。
        """
        if not items:
            return

        if max_workers is None:
            max_workers = self._default_max_workers()
        max_workers = max(1, int(max_workers))

        uniq: List[Tuple[str, str, Any]] = []
        seen = set()
        for vh, vl, m in items:
            k = _sha1_key(vh, vl)
            if k in seen:
                continue
            seen.add(k)
            uniq.append((vh, vl, m))

        if max_workers <= 1 or len(uniq) <= 1:
            for vh, vl, m in uniq:
                self.score01_from_ab2_model(vh, vl, m)
            return

        with ThreadPoolExecutor(max_workers=max_workers) as ex:
            futs = [ex.submit(self.score01_from_ab2_model, vh, vl, m) for (vh, vl, m) in uniq]
            for fut in as_completed(futs):
                try:
                    fut.result()
                except Exception:
                    pass

    def _load_cache(self) -> None:
        p = pathlib.Path(self.cache_tsv)
        if not p.exists():
            return
        with p.open("r") as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                cols = line.split("\t")
                if len(cols) < 10:
                    continue
                key = cols[0]
                try:
                    res = RosettaIAResult(
                        key=key,
                        dG=float(cols[1]),
                        dSASA=float(cols[2]),
                        SC=float(cols[3]),
                        HB=float(cols[4]),
                        ddG=float(cols[5]) if cols[5] != "NA" else None,
                        relax_sec=int(cols[6]),
                        ia_sec=int(cols[7]),
                        total_sec=int(cols[8]),
                        out_dir=cols[9],
                    )
                    self._cache[key] = res
                except Exception:
                    continue

    def _append_cache(self, res: RosettaIAResult) -> None:
        p = pathlib.Path(self.cache_tsv)
        if not p.exists():
            with p.open("w") as f:
                f.write("#key\tdG\tdSASA\tSC\tHB\tddG\trelax_sec\tia_sec\ttotal_sec\tout_dir\n")
        ddg_str = "NA" if res.ddG is None else f"{res.ddG:.6f}"
        with p.open("a") as f:
            f.write(
                f"{res.key}\t{res.dG:.6f}\t{res.dSASA:.6f}\t{res.SC:.6f}\t{res.HB:.6f}\t"
                f"{ddg_str}\t{res.relax_sec}\t{res.ia_sec}\t{res.total_sec}\t{res.out_dir}\n"
            )

    def _sigmoid(self, x: float) -> float:
        return 1.0 / (1.0 + math.exp(-x))

    def _ddg_to_score01(self, ddg: float) -> float:
        x = -ddg / self.ddg_scale
        s = self._sigmoid(x)
        eps = 1e-6
        return max(eps, min(1.0 - eps, float(s)))

    # ===== fixed-backbone: テンプレ複合体PDB上で抗体鎖のみ固定バックボーン変異 =====
    def _write_fixedbb_complex(self, out_pdb: pathlib.Path, vh: str, vl: str) -> None:
        """
        template_pdb を「複合体テンプレ」として読み、
        heavy/light 指定チェーンの先頭から len(vh)/len(vl) だけを目標配列に合わせる。
        変異した残基は側鎖原子を落とし（N,CA,C,Oのみ残す）→ Rosetta が再構築する前提。

        ★最小追加:
          - fixedbb_heavy_chains / fixedbb_light_chains を順に処理（ABHL_CG 対応）
          - PDBIO がヘッダ(SSBONDなど)を落とすので、テンプレのヘッダを保持して合成する
            ただし変異でCYSでなくなったSSBONDは落とす
        """
        parser = PDBParser(QUIET=True)
        st = parser.get_structure("tmpl", self.template_pdb)
        model = next(st.get_models())

        def _mutate_chain(chain_id: str, target: str) -> int:
            if chain_id not in model:
                present = [c.id for c in model.get_chains()]
                raise KeyError(f"Chain {chain_id} not found in template_pdb. present={present}")

            chain = model[chain_id]
            residues = [r for r in chain.get_residues() if (r.id[0] == " ")]
            if len(residues) < len(target):
                raise ValueError(f"Chain {chain_id}: residues({len(residues)}) < target_len({len(target)})")

            nmut = 0
            for i, aa1 in enumerate(target):
                aa1 = aa1.upper()
                if aa1 not in _AA1_TO_AA3:
                    continue
                res = residues[i]
                cur1 = _AA3_TO_AA1.get(res.resname.strip().upper(), "X")
                if cur1 == aa1:
                    continue

                res.resname = _AA1_TO_AA3[aa1]

                keep = {"N", "CA", "C", "O"}
                for at in list(res.get_atoms()):
                    if at.get_id().strip() not in keep:
                        try:
                            res.detach_child(at.get_id())
                        except Exception:
                            pass

                nmut += 1
            return nmut

        # ★複数チェーン対応（A/H と B/L を同時に置換できる）
        for cid in self.fixedbb_heavy_chains:
            _mutate_chain(cid, vh)
        for cid in self.fixedbb_light_chains:
            _mutate_chain(cid, vl)

        # ---- テンプレヘッダ(SSBOND等)を保持しつつ、PDBIOのATOM以降と結合 ----
        template_lines = pathlib.Path(self.template_pdb).read_text().splitlines(True)

        def _get_resname(chain_id: str, resseq: int, icode: str) -> Optional[str]:
            chain_id = str(chain_id).strip()
            icode = icode if (icode and icode.strip()) else " "
            if chain_id not in model:
                return None
            ch = model[chain_id]
            rid = (" ", int(resseq), icode)
            if rid not in ch:
                rid = (" ", int(resseq), " ")
                if rid not in ch:
                    return None
            return str(ch[rid].resname).strip().upper()

        header_lines: List[str] = []
        for line in template_lines:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                break

            if line.startswith("SSBOND"):
                parsed = _parse_ssbond_line(line)
                if not parsed:
                    # パース失敗は保守的に残す
                    header_lines.append(line)
                    continue
                c1, r1, i1, c2, r2, i2 = parsed
                rn1 = _get_resname(c1, r1, i1)
                rn2 = _get_resname(c2, r2, i2)
                if rn1 == "CYS" and rn2 == "CYS":
                    header_lines.append(line)
                # else: 変異でCYSでなくなったS-Sは落とす
                continue

            header_lines.append(line)

        # PDBIOで構造保存（ATOM部分を得る）
        io = PDBIO()
        io.set_structure(st)

        tmp = tempfile.NamedTemporaryFile(delete=False, suffix=".pdb", prefix="fixedbb_", dir=str(out_pdb.parent))
        tmp_path = tmp.name
        tmp.close()
        try:
            io.save(tmp_path)
            saved_lines = pathlib.Path(tmp_path).read_text().splitlines(True)
        finally:
            try:
                os.unlink(tmp_path)
            except Exception:
                pass

        # PDBIO側の先頭ヘッダ（もしあれば）を捨ててATOM/HETATM以降だけ使う
        i0 = 0
        while i0 < len(saved_lines) and not (saved_lines[i0].startswith("ATOM") or saved_lines[i0].startswith("HETATM")):
            i0 += 1
        body_lines = saved_lines[i0:]

        out_pdb.write_text("".join(header_lines) + "".join(body_lines))

    def score01_from_ab2_model(self, vh: str, vl: str, ab2_model) -> float:
        """
        - fixed_backbone=False: ab2_model.save() → PyMOL → complex
        - fixed_backbone=True : template複合体PDBを固定バックボーン変異して complex を作る（ab2_model は無視）
        """
        key = _sha1_key(vh, vl)

        lk = self._get_key_lock(key)
        with lk:
            with self._cache_lock:
                if (not self.force) and (key in self._cache):
                    res = self._cache[key]
                    if res.ddG is not None:
                        if self.parental_dG is None:
                            self.parental_dG = res.dG - res.ddG
                        return self._ddg_to_score01(res.ddG)

                    if self.parental_dG is None:
                        self.parental_dG = res.dG
                    return self._ddg_to_score01(ddg=(res.dG - self.parental_dG))

            try:
                out_dir = pathlib.Path(self.work_dir) / key
                if self.force and out_dir.exists():
                    shutil.rmtree(out_dir, ignore_errors=True)
                out_dir.mkdir(parents=True, exist_ok=True)

                variants_dir = out_dir / "variants"
                complexes_dir = out_dir / "complexes"
                variants_dir.mkdir(exist_ok=True)
                complexes_dir.mkdir(exist_ok=True)

                # (A) 固定バックボーンモード
                if self.fixed_backbone:
                    complex_pdb = complexes_dir / f"complex_variant_{key}.pdb"
                    self._write_fixedbb_complex(complex_pdb, vh, vl)

                # (B) 従来の AB2→PyMOL モード
                else:
                    variant_pdb = variants_dir / f"variant_{key}.pdb"
                    if ab2_model is None:
                        raise ValueError("ab2_model is None but fixed_backbone=False")
                    ab2_model.save(str(variant_pdb))

                    pymol_log = out_dir / "pymol_make_complex.log"

                    def _run_wrapper(arg2: str, arg3: str, tag: str) -> None:
                        wrapper = out_dir / f"_run_make_complex_{tag}.pml"
                        wrapper.write_text(
                            "python\n"
                            "import sys\n"
                            f'sys.argv = ["make_complex.pml", r"{self.template_pdb}", r"{arg2}", r"{arg3}", "--", r"{self.template_pdb}", r"{arg2}", r"{arg3}"]\n'
                            "python end\n"
                            f"@{self.make_complex_script}\n"
                            "quit\n"
                        )
                        with pymol_log.open("a") as f:
                            f.write(f"### RUN {tag}\n")
                            f.write(f"### template={self.template_pdb}\n")
                            f.write(f"### arg2={arg2}\n")
                            f.write(f"### arg3={arg3}\n")
                            f.write(f"### script={self.make_complex_script}\n")
                            subprocess.run([self.pymol_path, "-cq", str(wrapper)], check=True, stdout=f, stderr=f)

                    _run_wrapper(str(variants_dir), str(complexes_dir), "v_then_c")
                    cands = sorted(complexes_dir.glob("complex_*.pdb"))
                    if len(cands) == 0:
                        _run_wrapper(str(complexes_dir), str(variants_dir), "c_then_v")
                        cands = sorted(complexes_dir.glob("complex_*.pdb"))

                    complex_pdb = complexes_dir / f"complex_variant_{key}.pdb"
                    if not complex_pdb.exists():
                        if len(cands) == 1:
                            complex_pdb = cands[0]
                        else:
                            raise FileNotFoundError(f"complex pdb not found in {complexes_dir}")

                # 3) relax
                t0 = int(time.time())
                relax_log = out_dir / "relax.log"
                relax_out_dir = out_dir / "relax_out"
                relax_out_dir.mkdir(exist_ok=True)

                relax_cmd = [
                    self.relax_path,
                    "-database", self.db_path,
                    "-s", str(complex_pdb),
                    "-nstruct", "1",
                    "-use_input_sc",
                    "-relax:constrain_relax_to_start_coords",
                    "-out:pdb", "1",
                    "-out:path:all", str(relax_out_dir),
                    "-overwrite",
                ]

                if self.relax_default_repeats is not None and self.relax_default_repeats > 1:
                    relax_cmd += ["-relax:default_repeats", str(self.relax_default_repeats)]

                if self.total_threads > 1:
                    relax_cmd += ["-multithreading:total_threads", str(self.total_threads)]

                with relax_log.open("w") as f:
                    subprocess.run(relax_cmd, check=True, stdout=f, stderr=f)

                t1 = int(time.time())
                relax_sec = t1 - t0

                tag = complex_pdb.stem
                rlx = relax_out_dir / f"{tag}_0001.pdb"
                if not rlx.exists():
                    cands = sorted(relax_out_dir.glob("*_0001.pdb"))
                    if len(cands) == 1:
                        rlx = cands[0]
                    else:
                        raise FileNotFoundError(f"relaxed pdb not found in {relax_out_dir}")

                # 4) InterfaceAnalyzer
                t2 = int(time.time())
                ia_log = out_dir / "ia.log"
                ia_sc = out_dir / "ia.sc"

                ia_cmd = [
                    self.ia_path,
                    "-database", self.db_path,
                    "-in:file:s", str(rlx),
                    "-interface", self.interface,
                    "-pack_input", "1",
                    "-pack_separated", "1",
                    "-score:weights", "ref2015",
                    "-add_regular_scores_to_scorefile", "1",
                    "-ignore_zero_occupancy", "false",
                    "-out:file:score_only", str(ia_sc),
                    "-overwrite",
                ]
                if self.total_threads > 1:
                    ia_cmd += ["-multithreading:total_threads", str(self.total_threads)]

                with ia_log.open("w") as f:
                    subprocess.run(ia_cmd, check=True, stdout=f, stderr=f)

                t3 = int(time.time())
                ia_sec = t3 - t2
                total_sec = t3 - t0

                dG, dSASA, SC, HB = _parse_ia_scorefile(str(ia_sc))

                if self.parental_dG is None:
                    with self._cache_lock:
                        if self.parental_dG is None:
                            self.parental_dG = dG
                ddG = dG - float(self.parental_dG)

                res = RosettaIAResult(
                    key=key,
                    dG=dG,
                    dSASA=dSASA,
                    SC=SC,
                    HB=HB,
                    ddG=ddG,
                    relax_sec=relax_sec,
                    ia_sec=ia_sec,
                    total_sec=total_sec,
                    out_dir=str(out_dir),
                )

                with self._cache_lock:
                    self._cache[key] = res
                    self._append_cache(res)

                return self._ddg_to_score01(ddG)

            except Exception as e:
                print(f"[RosettaIA] failed for key={key}: {e}")
                return 0.5 if self.on_fail == "neutral" else 0.0
