"""Tee stdout/stderr to a per-run log file.

The pipeline scripts run NORDic which prints directly to stdout; we want
both interactive visibility and a captured copy on disk. This module
provides a small Tee class and a `setup_logging_tee` helper that the
consumer wires into its own logger.
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path
from typing import Optional


class _Tee:
    """Write to both a file and the original stream."""

    def __init__(self, stream, logfile):
        self._stream = stream
        self._logfile = logfile

    def write(self, data):
        self._stream.write(data)
        self._logfile.write(data)
        self._logfile.flush()

    def flush(self):
        self._stream.flush()
        self._logfile.flush()


def setup_logging_tee(
    output_dir: Path,
    logger: Optional[logging.Logger] = None,
) -> None:
    """Redirect stdout + stderr to `output_dir/out.log` and the original streams.

    If `logger` is supplied, its StreamHandlers are repointed at the new
    tee'd stdout so logger.info() messages are also captured in the file.
    """
    logfile = open(output_dir / "out.log", "a")
    sys.stdout = _Tee(sys.__stdout__, logfile)
    sys.stderr = _Tee(sys.__stderr__, logfile)
    if logger is not None:
        for h in logger.handlers:
            if isinstance(h, logging.StreamHandler):
                h.setStream(sys.stdout)
