#!/usr/bin/env python3
"""Verify the supplied point-96 actual two-chain directly.

This verifies the declared full Steenrod boundary identity. It does not
reproduce construction of the chain from the unavailable producer inputs,
verify a halved intermediate chain, or establish a geometric theorem.
"""
from pathlib import Path
import argparse
import hashlib
import json
import runpy
import sys
import time

ENGINE = "verification/additional-inputs/independent_point96_literal_replay.py"
ENGINE_SHA256 = "5f9082d9fd262b16da8933cb00a48aa36474a3ed25e5ed1b08850d73bbad9c07"
CHAIN = "verification/additional-inputs/POINT96_LITERAL_ACTUAL_TWO_CHAIN.json"
CHAIN_SHA256 = "24685fd7e2eeb1f5e5256d8161070b072fc42beb76261d9407c27f4c75c6d32b"

def bound(path, expected):
    actual = hashlib.sha256(path.read_bytes()).hexdigest()
    if actual != expected:
        raise ValueError("Input digest mismatch: " + path.name)
    return actual

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--engine", type=Path, help="Alternative location of the same digest-bound engine")
    args = parser.parse_args(argv)
    started = time.monotonic()
    sys.dont_write_bytecode = True
    try:
        engine = args.engine or args.root / ENGINE
        chain_path = args.root / CHAIN
        bound(engine, ENGINE_SHA256)
        bound(chain_path, CHAIN_SHA256)
        ns = runpy.run_path(str(engine), run_name="point96_boundary_definitions")
        rows = json.loads(chain_path.read_text())
        if not isinstance(rows, list) or not all(
            isinstance(r, list) and len(r) == 5
            and all(isinstance(v, int) and not isinstance(v, bool) for v in r)
            for r in rows
        ):
            raise ValueError("Invalid actual two-chain format")
        chain = {tuple(r) for r in rows}
        if len(rows) != len(chain) or len(chain) != 4322:
            raise ValueError("Unexpected chain size or duplicate terms")
        if not all(a > 0 and b > 0 and 0 <= i < 6 and 0 <= l < 193 and 0 <= e < 100
                   and a + b + 2 * (i + l + e) == 198
                   for a, b, i, l, e in chain):
            raise ValueError("Actual chain violates positivity, caps or grading")
        primary = {
            (99 - i - k, i, k, 0)
            for k in range(97)
            if ns["parity"](192 - k, k)
            for i in (0, 2)
        }
        residual = ns["d2"](chain, actual=True) ^ ns["first"](primary, actual=True)
        if residual:
            raise ValueError("Nonzero actual boundary residual: " + str(len(residual)))
        primary_boundary = set()
        for a, i, l, e in primary:
            primary_boundary.symmetric_difference_update(ns["sq"](a, (i, l, e)))
        if primary_boundary:
            raise ValueError("Nonzero primary module boundary")
        print(json.dumps({
            "success": True,
            "scope": "Direct full-Steenrod boundary of the supplied actual point-96 chain; no producer reconstruction or geometric theorem verification",
            "engine": ENGINE, "engine_sha256": ENGINE_SHA256,
            "input": CHAIN, "input_sha256": CHAIN_SHA256,
            "actual_chain_terms": len(chain), "actual_internal_degree": 198,
            "primary_terms": len(primary),
            "actual_boundary_residual": len(residual),
            "primary_module_boundary": len(primary_boundary),
            "elapsed_seconds": time.monotonic() - started
        }, sort_keys=True))
        return 0
    except Exception as exc:
        print(json.dumps({"success": False, "error": str(exc)}, sort_keys=True))
        return 1

if __name__ == "__main__":
    raise SystemExit(main())
