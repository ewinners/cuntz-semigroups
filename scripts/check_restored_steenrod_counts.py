#!/usr/bin/env python3
"""Replay retained old-primitive support and paired-coordinate counts.

This checks only the coefficient identity and finite Hilbert-series counts
specified below. It does not replay the entire Steenrod boundary, compute an
Adem matrix rank, or establish a geometric theorem.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

INPUTS = (
    ("verification/stage5/physical/base_ordinary_chain_F2.json",
     "97f374dc41f9fbad98eee7e7dd5a11af9fba97475dac7aa9d2186000af772d15"),
    ("verification/stage5/physical/final_selected_rows_F2.json",
     "44f9baa37bbeaaf09f8a2811503b6fb8e5c725146ab6b34b8470131e2c87fa5c"),
)
EXPECTED_SUPPORT = {
    "base_11_monomials": 1928,
    "selected_11_monomials": 45772,
    "combined_11_monomials": 47700,
    "outside_positive_y_even_x": 22377,
    "y_exponent_zero": 4579,
    "x_exponent_odd": 19912,
    "w4_t116_coefficient": 1,
}
CASES = (
    ((6, 10, 18, 27), 26, (3915, 2891, 1982)),
    ((6, 10, 37, 96, 123), 122, (1204210, 1000605, 603836)),
)


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def dimensions(caps: tuple[int, ...], degree: int, paired: bool) -> list[int]:
    """Coefficients of the finite monomial-basis generating function.

    The appended Euler coordinate is penultimate; the auxiliary variable is
    last. The paired space V retains exactly the even appended exponents.
    """
    values = [1] + [0] * degree
    for index, cap in enumerate(caps):
        result = [0] * (degree + 1)
        step = 2 if paired and index == len(caps) - 2 else 1
        for exponent in range(0, min(cap, degree + 1), step):
            for old_degree in range(degree - exponent + 1):
                result[old_degree + exponent] += values[old_degree]
        values = result
    return values


def check(root: Path) -> dict:
    supports = []
    inputs = []
    for relative, expected_digest in INPUTS:
        payload = (root / relative).read_bytes()
        digest = hashlib.sha256(payload).hexdigest()
        require(digest == expected_digest, "Input digest mismatch: " + relative)
        rows = json.loads(payload)
        require(isinstance(rows, list), "Expected a tuple array: " + relative)
        coefficient = set()
        selected_terms = 0
        for row in rows:
            require(
                isinstance(row, list) and len(row) == 7
                and all(type(entry) is int and entry >= 0 for entry in row),
                "Invalid seven-entry tuple: " + relative,
            )
            require(sum(row) == 122, "Wrong tuple internal degree: " + relative)
            if row[:2] == [1, 1]:
                selected_terms += 1
                monomial = tuple(row[2:])
                coefficient.symmetric_difference_update((monomial,))
        supports.append(coefficient)
        inputs.append({
            "file": relative, "sha256": digest, "bytes": len(payload),
            "tuples_checked": len(rows), "selected_11_terms": selected_terms,
            "every_tuple_internal_degree": 122,
        })
    combined = supports[0] ^ supports[1]
    support = {
        "base_11_monomials": len(supports[0]),
        "selected_11_monomials": len(supports[1]),
        "combined_11_monomials": len(combined),
        "outside_positive_y_even_x": sum(
            monomial[1] == 0 or monomial[0] % 2 == 1
            for monomial in combined
        ),
        "y_exponent_zero": sum(monomial[1] == 0 for monomial in combined),
        "x_exponent_odd": sum(monomial[0] % 2 for monomial in combined),
        "w4_t116_coefficient": int((0, 0, 0, 4, 116) in combined),
    }
    require(support == EXPECTED_SUPPORT, "Old-primitive support count mismatch")

    coordinate_cases = []
    for caps, degree, expected in CASES:
        full = dimensions(caps, degree, paired=False)
        paired = dimensions(caps, degree, paired=True)
        powers = []
        power = 1
        while power <= degree:
            powers.append(power)
            power *= 2
        original = sum(full[degree - power] for power in powers)
        normalized = sum(full[degree - power] for power in powers if power >= 2)
        triangular = paired[degree - 3] + sum(
            paired[degree - power] for power in powers if power >= 2
        )
        actual = (original, normalized, triangular)
        require(actual == expected, "Paired-coordinate count mismatch at D=" + str(degree))
        coordinate_cases.append({
            "caps": list(caps), "internal_degree": degree,
            "power_square_coordinates": original,
            "normalized_coordinates": normalized,
            "triangular_coordinates": triangular,
        })
    return {
        "schema": "restored-steenrod-counts-v1",
        "passed": True,
        "scope": (
            "Exact (1,1) coefficient support of the specified old primitive, "
            "input tuple degrees, and six finite paired-coordinate counts. "
            "No full-chain differential replay, Adem rank computation, or "
            "geometric theorem verification is asserted."
        ),
        "inputs": inputs,
        "old_primitive_support": support,
        "paired_coordinate_counts": coordinate_cases,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root", type=Path, default=Path(__file__).resolve().parents[1],
        help="Publication checkout root (default: parent of scripts directory).",
    )
    args = parser.parse_args()
    try:
        report = check(args.root)
    except (OSError, ValueError, TypeError, KeyError) as exc:
        print(json.dumps({"schema": "restored-steenrod-counts-v1",
                          "passed": False, "error": str(exc)}, indent=2))
        return 1
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
