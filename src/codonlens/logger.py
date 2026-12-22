# Author: Naveen Duhan
# Created: 2025-07-20

"""
Logging configuration for CodonLens command-line runs.
"""

import logging
import sys
from pathlib import Path


def setup_logging(log_file=None, log_level="INFO", console=False):
    """
    Configure the package logger with optional file and stderr handlers.

    Args:
        log_file (str | Path | None): Destination path for the run log file.
        log_level (str): Logging threshold ('DEBUG', 'INFO', 'WARNING', or 'ERROR').
        console (bool): Whether to mirror log messages to stderr.

    Returns:
        logging.Logger: Configured CodonLens logger instance.
    """

    logger = logging.getLogger("CodonLens")
    logger.setLevel(getattr(logging, str(log_level).upper(), logging.INFO))
    logger.handlers.clear()
    logger.propagate = False

    formatter = logging.Formatter("%(asctime)s - %(name)s - %(levelname)s - %(message)s")

    if console:
        console_handler = logging.StreamHandler(sys.stderr)
        console_handler.setFormatter(formatter)
        logger.addHandler(console_handler)

    if log_file is not None:
        log_path = Path(log_file)
        log_path.parent.mkdir(parents=True, exist_ok=True)
        file_handler = logging.FileHandler(log_path, encoding="utf-8")
        file_handler.setFormatter(formatter)
        logger.addHandler(file_handler)

    if not logger.handlers:
        logger.addHandler(logging.NullHandler())

    return logger
