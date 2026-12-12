#!/usr/bin/env python3
"""Compatibility entry point for the portable finite nonzero-eta checker.

The former driver required an unavailable auxiliary helper. The replacement
constructs the finite cobar differential and checks the supplied certificate
directly. It writes JSON to stdout and never replaces the supplied data.
"""
from pathlib import Path
import sys

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from check_mixed_c5_eta import main

if __name__ == "__main__":
    raise SystemExit(main())
