"""ABodyBuilder2 structure handling and the framework-aligned CDR RMSD score."""

from __future__ import annotations

import hashlib
import logging
import math
import os
import pathlib
import tempfile
from typing import TYPE_CHECKING

import numpy as np
from Bio.PDB import PDBParser, Superimposer

if TYPE_CHECKING:
    from Bio.PDB.Atom import Atom
    from ImmuneBuilder.model import Model as AB2Model


_BACKBONE_ATOMS = ("N", "CA", "C", "O")


class CDRStructureMixin:
    """Own the shared structure predictor, parental reference and CDR score."""

    def _init_structure(
        self,
        ab2_enable: bool,
        ab2_overwrite: bool,
        ab2_numbering: str,
        ab2_out_dir: str | None,
        start_mouse_vh: str | None,
        start_mouse_vl: str | None,
        cdr_rmsd_max: float,
    ) -> None:
        self.cdr_rmsd_max = max(0.1, cdr_rmsd_max)
        self._ab2_enable = bool(ab2_enable)
        self._ab2_overwrite = bool(ab2_overwrite)
        self._ab2_numbering = ab2_numbering
        self._ab2_dir = None
        self._ab2 = None
        self._ab2_seen = set()

        self._start_mouse_cdr_atoms: dict[str, list["Atom"]] | None = None
        self._start_mouse_fr_atom_map: dict[tuple[str, int, str, str], "Atom"] | None = None
        self._ab2_superimposer: Superimposer | None = None

        if self._ab2_enable:
            out_dir = ab2_out_dir or "sandbox/abodybuilder2"
            out_dir = os.path.expandvars(out_dir)
            self._ab2_dir = pathlib.Path(out_dir)
            self._ab2_dir.mkdir(parents=True, exist_ok=True)
            try:
                # ImmuneBuilder disables process-wide logging during import.
                previous_logging_disable = logging.root.manager.disable
                try:
                    from ImmuneBuilder import ABodyBuilder2
                finally:
                    logging.disable(previous_logging_disable)

                self._ab2 = ABodyBuilder2(numbering_scheme=self._ab2_numbering)
                self._ab2_superimposer = Superimposer()
                print(f"[AB2] enable: out_dir={self._ab2_dir} numbering={self._ab2_numbering}")

                if self.w_cdr_rmsd > 0.0 and start_mouse_vh and start_mouse_vl:
                    try:
                        print(
                            f"[CDR-RMSD] Modeling start mouse (VH:{len(start_mouse_vh)}, VL:{len(start_mouse_vl)})"
                        )
                        m_ref = self._ab2.predict({"H": start_mouse_vh, "L": start_mouse_vl})
                        # Each extractor can call model.save(), which triggers refinement.
                        # Keep independent saves in this order for the parent and candidate.
                        self._start_mouse_cdr_atoms = self._extract_all_cdr_ca_atoms(m_ref)
                        self._start_mouse_fr_atom_map = self._extract_fr_backbone_atom_map(m_ref)

                        if self._start_mouse_cdr_atoms and self._start_mouse_fr_atom_map:
                            example_len = len(self._start_mouse_cdr_atoms.get("H1", []))
                            print(
                                f"[CDR-RMSD] Start mouse CDR atoms extracted (e.g., H1: {example_len} atoms)"
                            )
                        else:
                            print("[CDR-RMSD] Reference extraction empty. Disabling CDR-RMSD.")
                            raise RuntimeError(
                                "Failed to extract CDR/FR backbone atoms from reference model."
                            )
                    except Exception as e:
                        print(
                            f"[CDR-RMSD] Failed to model/extract start mouse, disabling CDR-RMSD reward: {e}"
                        )
                        self.w_cdr_rmsd = 0.0
                elif self.w_cdr_rmsd > 0.0:
                    print(
                        "[CDR-RMSD] w_cdr_rmsd > 0.0 but start_mouse_vh/vl not provided. Disabling CDR-RMSD reward."
                    )
                    self.w_cdr_rmsd = 0.0

            except Exception as e:
                print(f"[AB2] init failed -> disabled: {e}")
                self._ab2_enable = False
                self.w_cdr_rmsd = 0.0

    def _get_or_create_ab2_model(self, node) -> "AB2Model" | None:
        """Return the node-cached ABodyBuilder2 model, predicting it if needed."""
        if hasattr(node, "_ab2_model_cache"):
            return node._ab2_model_cache
        if not (self._ab2_enable and self._ab2):
            node._ab2_model_cache = None
            return None
        try:
            m = self._ab2.predict({"H": node.heavy_seq, "L": node.light_seq})
            node._ab2_model_cache = m
            return m
        except Exception:
            node._ab2_model_cache = None
            return None

    def _extract_all_cdr_ca_atoms(self, model: "AB2Model") -> dict[str, list["Atom"]] | None:
        """Collect available backbone atoms (N, CA, C, O) for each labeled loop."""
        if not model:
            return None

        structural_model = None
        if hasattr(model, "model") and hasattr(model.model, "chains"):
            structural_model = model.model
        elif hasattr(model, "chains"):
            structural_model = model
        else:
            tmp_path = None
            try:
                with tempfile.NamedTemporaryFile(suffix=".pdb", delete=False) as tmp:
                    tmp_path = tmp.name
                model.save(tmp_path)

                parser = PDBParser(QUIET=True)
                structure = parser.get_structure("ab2", tmp_path)
                try:
                    mdl = next(structure.get_models())
                except StopIteration:
                    print("[AB2] _extract_all_cdr_ca_atoms: Fallback failed (no models).")
                    return None

                def in_cdr_imgt(resseq: int, icode: str, which: str) -> bool:
                    if which == "1":
                        return 27 <= resseq <= 38
                    if which == "2":
                        return 56 <= resseq <= 65
                    if which == "3":
                        return (105 <= resseq <= 117) or (
                            resseq in (111, 112) and (icode or "").strip()
                        )
                    return False

                out: dict[str, list["Atom"]] = {}
                for cid, _ in {
                    "H": ["H1", "H2", "H3"],
                    "L": ["L1", "L2", "L3"],
                }.items():
                    ids = [c.get_id() for c in mdl]
                    chain = mdl[cid] if cid in ids else None
                    if chain is None:
                        continue
                    for res in chain:
                        _, resseq, icode = res.id
                        if in_cdr_imgt(resseq, icode, "1"):
                            for an in _BACKBONE_ATOMS:
                                if res.has_id(an):
                                    out.setdefault(f"{cid}1", []).append(res[an])
                        if in_cdr_imgt(resseq, icode, "2"):
                            for an in _BACKBONE_ATOMS:
                                if res.has_id(an):
                                    out.setdefault(f"{cid}2", []).append(res[an])
                        if in_cdr_imgt(resseq, icode, "3"):
                            for an in _BACKBONE_ATOMS:
                                if res.has_id(an):
                                    out.setdefault(f"{cid}3", []).append(res[an])

                if not out:
                    print("[AB2] _extract_all_cdr_ca_atoms: No CDRs found in the PDB fallback.")
                    return None
                return out
            except Exception as e:
                print(f"[AB2] _extract_all_cdr_ca_atoms: Fallback failed: {e}")
                return None
            finally:
                if tmp_path and os.path.exists(tmp_path):
                    try:
                        os.unlink(tmp_path)
                    except Exception:
                        pass

        cdr_atoms: dict[str, list["Atom"]] = {}
        cdr_map = {"H": ["H1", "H2", "H3"], "L": ["L1", "L2", "L3"]}
        cdr_debug_log: list[str] = []

        try:
            for chain_id, cdr_names in cdr_map.items():
                if chain_id not in getattr(structural_model, "chains", {}):
                    cdr_debug_log.append(f"Chain {chain_id} not found in model")
                    continue
                chain = structural_model.chains[chain_id]
                cdr_debug_log.append(f"Processing Chain {chain_id}")

                for cdr_name in cdr_names:
                    if not hasattr(chain, "get_cdr"):
                        cdr_debug_log.append(f"-> {cdr_name}: chain has no get_cdr()")
                        continue
                    cdr_residues = chain.get_cdr(cdr_name)
                    if not cdr_residues:
                        cdr_debug_log.append(
                            f"-> {cdr_name}: Not found (get_cdr returned None/empty)"
                        )
                        continue

                    atoms: list["Atom"] = []
                    for res in cdr_residues:
                        for an in _BACKBONE_ATOMS:
                            try:
                                if an in res:
                                    atoms.append(res[an])
                            except Exception:
                                pass

                    if atoms:
                        cdr_atoms[cdr_name] = atoms
                        cdr_debug_log.append(f"-> {cdr_name}: {len(atoms)} backbone atoms")
                    else:
                        cdr_debug_log.append(f"-> {cdr_name}: residues found but NO backbone atoms")

            if not cdr_atoms:
                print(
                    f"[AB2] _extract_all_cdr_ca_atoms: No CDRs found. Debug log: {'; '.join(cdr_debug_log)}"
                )
            return cdr_atoms
        except Exception as e:
            print(f"[AB2] _extract_all_cdr_ca_atoms failed: {e}")
            return None

    def _extract_fr_backbone_atom_map(
        self, model: "AB2Model"
    ) -> dict[tuple[str, int, str, str], "Atom"] | None:
        if not model:
            return None

        structural_model = None
        if hasattr(model, "model") and hasattr(model.model, "chains"):
            structural_model = model.model
        elif hasattr(model, "chains"):
            structural_model = model
        else:
            structural_model = None

        def in_cdr_imgt(resseq: int, icode: str) -> bool:
            if 27 <= resseq <= 38:
                return True
            if 56 <= resseq <= 65:
                return True
            if (105 <= resseq <= 117) or (resseq in (111, 112) and (icode or "").strip()):
                return True
            return False

        fr_map: dict[tuple[str, int, str, str], "Atom"] = {}

        try:
            if structural_model is not None and hasattr(structural_model, "chains"):
                for cid in ("H", "L"):
                    if cid not in structural_model.chains:
                        continue
                    chain = structural_model.chains[cid]

                    residues = None
                    if hasattr(chain, "residues"):
                        residues = chain.residues
                    if residues is None:
                        try:
                            residues = list(chain)
                        except Exception:
                            residues = None

                    if residues is None:
                        raise RuntimeError("chain residues not iterable")

                    for res in residues:
                        try:
                            _, resseq, icode = res.id  # type: ignore[attr-defined]
                        except Exception:
                            continue
                        if in_cdr_imgt(resseq, icode):
                            continue
                        for an in _BACKBONE_ATOMS:
                            try:
                                if an in res:
                                    key = (cid, int(resseq), str(icode or ""), an)
                                    fr_map[key] = res[an]
                            except Exception:
                                pass

                if fr_map:
                    return fr_map

            tmp_path = None
            try:
                with tempfile.NamedTemporaryFile(suffix=".pdb", delete=False) as tmp:
                    tmp_path = tmp.name
                model.save(tmp_path)
                parser = PDBParser(QUIET=True)
                structure = parser.get_structure("ab2", tmp_path)
                mdl = next(structure.get_models())

                for cid in ("H", "L"):
                    ids = [c.get_id() for c in mdl]
                    chain = mdl[cid] if cid in ids else None
                    if chain is None:
                        continue
                    for res in chain:
                        _, resseq, icode = res.id
                        if in_cdr_imgt(resseq, icode):
                            continue
                        for an in _BACKBONE_ATOMS:
                            if res.has_id(an):
                                key = (cid, int(resseq), str(icode or ""), an)
                                fr_map[key] = res[an]
                return fr_map if fr_map else None
            finally:
                if tmp_path and os.path.exists(tmp_path):
                    try:
                        os.unlink(tmp_path)
                    except Exception:
                        pass
        except Exception as e:
            print(f"[AB2] _extract_fr_backbone_atom_map failed: {e}")
            return None

    def _match_fr_atoms(
        self,
        ref_map: dict[tuple[str, int, str, str], "Atom"],
        gen_map: dict[tuple[str, int, str, str], "Atom"],
    ) -> tuple[list["Atom"], list["Atom"]]:
        """Match framework atoms by chain, residue number, insertion code and atom name."""
        if not ref_map or not gen_map:
            return ([], [])
        keys = set(ref_map.keys()) & set(gen_map.keys())
        if not keys:
            return ([], [])
        atom_order = {an: i for i, an in enumerate(_BACKBONE_ATOMS)}

        def _sort_key(k: tuple[str, int, str, str]):
            cid, resseq, icode, an = k
            return (0 if cid == "H" else 1, resseq, icode, atom_order.get(an, 99))

        keys_sorted = sorted(keys, key=_sort_key)
        ref_list = [ref_map[k] for k in keys_sorted]
        gen_list = [gen_map[k] for k in keys_sorted]
        return (ref_list, gen_list)

    def _ab2_maybe_model(self, vh: str, vl: str, model: "AB2Model" | None) -> None:
        if not (self._ab2_enable and self._ab2_dir and model):
            return

        key = hashlib.sha1(f"{vh}|{vl}".encode()).hexdigest()[:16]
        if key in self._ab2_seen:
            return

        out_pdb = self._ab2_dir / f"{key}.pdb"
        if out_pdb.exists() and not self._ab2_overwrite:
            self._ab2_seen.add(key)
            return

        try:
            model.save(str(out_pdb))
            try:
                with (self._ab2_dir / "ab2_pairs.tsv").open("a") as fp:
                    fp.write(f"{key}\t{len(vh)}\t{len(vl)}\t{vh}|{vl}\n")
            except Exception:
                pass
            print(f"[AB2] saved {out_pdb.name} (VH:{len(vh)} VL:{len(vl)})")
        except Exception as e:
            print(f"[AB2] failed ({key}): {e}")
        finally:
            self._ab2_seen.add(key)

    def _cdr_rmsd_01(self, node) -> float:
        """Align frameworks once, average matched loop RMSDs in Å, then scale."""
        if (
            self.w_cdr_rmsd <= 0.0
            or not self._start_mouse_cdr_atoms
            or not self._start_mouse_fr_atom_map
            or not self._ab2_superimposer
        ):
            return 0.0

        m_gen = self._get_or_create_ab2_model(node)
        if m_gen is None:
            return 0.0

        gen_cdr_atoms = self._extract_all_cdr_ca_atoms(m_gen)
        if gen_cdr_atoms is None:
            return 0.0
        gen_fr_atom_map = self._extract_fr_backbone_atom_map(m_gen)
        if not gen_fr_atom_map:
            return 0.0

        ref_fr_list, gen_fr_list = self._match_fr_atoms(
            self._start_mouse_fr_atom_map, gen_fr_atom_map
        )
        if len(ref_fr_list) < 3 or len(ref_fr_list) != len(gen_fr_list):
            return 0.0

        # Fit one transform to the shared VH and VL framework atoms. Applying
        # it to every loop preserves each loop's displacement from the framework.
        try:
            self._ab2_superimposer.set_atoms(ref_fr_list, gen_fr_list)
            rot, tran = self._ab2_superimposer.rotran
        except Exception:
            return 0.0

        def _coords(atoms: list["Atom"]) -> np.ndarray:
            if not atoms:
                return np.empty((0, 3), dtype=float)
            return np.vstack([a.get_coord() for a in atoms]).astype(float)

        total_rmsd = 0.0
        cdr_count = 0

        ref_cdr_atoms = self._start_mouse_cdr_atoms
        # Compare atoms in extraction order. Only loops with equal, nonzero
        # atom counts contribute, and each included loop has equal weight.
        for name in ref_cdr_atoms.keys():
            ref_atoms = ref_cdr_atoms.get(name)
            gen_atoms = gen_cdr_atoms.get(name)

            if not (ref_atoms and gen_atoms):
                continue
            if len(ref_atoms) != len(gen_atoms) or len(ref_atoms) == 0:
                continue

            ref_xyz = _coords(ref_atoms)
            gen_xyz = _coords(gen_atoms)
            if ref_xyz.shape != gen_xyz.shape or ref_xyz.size == 0:
                continue

            gen_xyz_aligned = gen_xyz.dot(rot) + tran

            diff = ref_xyz - gen_xyz_aligned
            rmsd = float(np.sqrt((diff * diff).sum() / ref_xyz.shape[0]))

            total_rmsd += rmsd
            cdr_count += 1

        if cdr_count == 0:
            return 0.0

        avg_rmsd = total_rmsd / cdr_count
        scaled_rmsd = avg_rmsd / self.cdr_rmsd_max

        # The raw sigmoid reaches 0.5 at 0.3 times cdr_rmsd_max.
        # Dividing by the value at zero gives identical structures a score of 1.
        raw_score = 1.0 / (1.0 + math.exp(10.0 * (scaled_rmsd - 0.3)))
        score_at_zero = 1.0 / (1.0 + math.exp(10.0 * (0.0 - 0.3)))
        score = raw_score / score_at_zero
        return float(max(0.0, min(1.0, score)))
