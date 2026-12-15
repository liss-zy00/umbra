"""Entry point: ``python -m src.required_field`` (inverse test: weakest field that closes the gap)."""

from __future__ import annotations

import sys
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src.pipeline.required_field_runner import main

if __name__ == "__main__":
    raise SystemExit(main())
