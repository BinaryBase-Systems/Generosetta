"""
Backward-compatible re-export of core biological API clients.
All modular clients live under analysis.engine.integrations.
"""
from .integrations import (
    AlphaGenomeClient,
    ClinVarClient,
    EnsemblClient,
    GnomADClient,
    HumanProteinAtlasClient,
    InterProClient,
    QuickGOClient,
    StringClient,
    UniProtClient,
)

__all__ = [
    "AlphaGenomeClient",
    "ClinVarClient",
    "EnsemblClient",
    "GnomADClient",
    "HumanProteinAtlasClient",
    "InterProClient",
    "QuickGOClient",
    "StringClient",
    "UniProtClient",
]
