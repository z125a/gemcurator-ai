"""
GEMCurator-AI Logging Configuration
=====================================
Centralized logging with configurable verbosity.

Usage:
    from modules.logger import get_logger
    logger = get_logger(__name__)
    logger.info("Processing...")
    logger.debug("Detail...")
"""

import logging
import sys

_configured = False


def setup_logging(level: str = "INFO"):
    """Configure root logger for GEMCurator-AI."""
    global _configured
    if _configured:
        return

    numeric_level = getattr(logging, level.upper(), logging.INFO)

    formatter = logging.Formatter(
        fmt="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
        datefmt="%H:%M:%S",
    )

    handler = logging.StreamHandler(sys.stdout)
    handler.setFormatter(formatter)

    root = logging.getLogger("gemcurator")
    root.setLevel(numeric_level)
    root.addHandler(handler)

    _configured = True


def get_logger(name: str) -> logging.Logger:
    """Get a logger for a module."""
    setup_logging()
    if not name.startswith("gemcurator"):
        name = f"gemcurator.{name}"
    return logging.getLogger(name)
