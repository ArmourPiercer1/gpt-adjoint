#!/usr/bin/env python3
"""Skill wrapper for the GPT AD CLI (works through a symlinked skill dir)."""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "python"))

from gpt_ad.__main__ import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())
