import logging

from .strategies import (
    AnalysisStrategy,
    FallbackStrategy,
    HumanStrategy,
    UniversalStrategy,
)

logger = logging.getLogger(__name__)


def get_strategy(organism_name: str | None, taxon_id: int | None = None) -> AnalysisStrategy:
    """
    Bio-Router factory: selects the right multi-database analysis pipeline
    based on NCBI Taxon ID and resolved organism name.
    """
    if taxon_id == 9606:
        logger.info("Router: Selected HumanStrategy (taxon_id=9606)")
        return HumanStrategy()

    if not organism_name:
        logger.warning("Router: Empty organism name — selecting FallbackStrategy")
        return FallbackStrategy()

    name_lower = organism_name.lower()

    if "homo sapiens" in name_lower or name_lower == "human":
        logger.info("Router: Selected HumanStrategy")
        return HumanStrategy()

    if any(tok in name_lower for tok in ("unknown", "synthetic", "vector", "artificial")):
        logger.info("Router: Selected FallbackStrategy (%s)", organism_name)
        return FallbackStrategy()

    logger.info("Router: Selected UniversalStrategy for '%s'", organism_name)
    return UniversalStrategy()
