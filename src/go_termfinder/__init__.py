"""Python API for GO-TermFinder."""

from .enrichment import EnrichmentResult, TermFinder
from .providers import AmbiguousGene, Annotations, Ontology, Term

from .reporting import write_text, write_tsv

__all__ = [
    "AmbiguousGene", "Annotations", "EnrichmentResult", "Ontology", "Term", "TermFinder",
    "write_text", "write_tsv",
]
