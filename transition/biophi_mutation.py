"""Compatibility with saved YAML files and imports using the original name."""

from .sapiens_mutation import AA20, SapiensMutationTransition, _imgt_major, _is_kabat_cdr

__all__ = ["BioPhiMutationTransition", "AA20", "_imgt_major", "_is_kabat_cdr"]


# ChemTSv3 1.0 discovers local classes by parsing class definitions in the source.
class BioPhiMutationTransition(SapiensMutationTransition):
    """Legacy name for SapiensMutationTransition."""
