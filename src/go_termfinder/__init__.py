"""Python API for GO-TermFinder."""

from .enrichment import EnrichmentResult, TermFinder
from .providers import AmbiguousGene, Annotations, Ontology, Term

__all__ = ["AmbiguousGene", "Annotations", "EnrichmentResult", "Ontology", "Term", "TermFinder"]
