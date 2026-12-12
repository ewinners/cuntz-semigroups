#!/usr/bin/env python3
"""Replay the finite full-Steenrod certificate for a nonzero eta action.

This driver replaces the unavailable historical c5_d0_probe helper with a
direct construction of the positive cobar words, their differentials and
finite F_2 matrix ranks.  It uses only the retained Milnor coproduct/projective
coaction and the supplied explicit dual functionals.  It does not verify the
separate Adams permanence or unitary-group arguments.  Output is JSON on
stdout; no supplied input is modified.
"""
from __future__ import annotations

import argparse
from functools import lru_cache
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

ENGINE = "verification/additional-inputs/c5_cobar_probe.py"
CERTIFICATE = "verification/additional-inputs/mixed_c5_nonzero_eta_certificate.json"
EXPECTED = {
    ENGINE: "8348dd1db8f160410919055a0ef1a0fa47fbd6f4a46663b842e987797e4f704d",
    CERTIFICATE: "aa9711525115a508991cd735f7a863832b6a079ec4df234ca73bacf4b3492f5c",
}
HISTORICAL_UNUSED_HELPER = (
    "089723817b39acd66b73ea92503e507e886920c421d7b61a8a82f2bf432aa8b2"
)
SCOPE = (
    "Finite full-Steenrod cobar algebra only: the specified cycles, supplied "
    "dual functionals, coproduct/coaction consistency, differential-square "
    "checks and six Ext vanishings/dimensions. No Adams permanence, hidden "
    "extension, geometric realization or unitary-group theorem is automated."
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def nested_tuple(value):
    return tuple(nested_tuple(x) for x in value) if isinstance(value, list) else value


def parity_sum(sets):
    result = set()
    for terms in sets:
        result.symmetric_difference_update(terms)
    return frozenset(result)


def rank_columns(columns):
    pivots = {}
    for vector in columns:
        while vector:
            p = vector.bit_length() - 1
            previous = pivots.get(p)
            if previous is None:
                pivots[p] = vector
                break
            vector ^= previous
    return len(pivots)


class Cobar:
    def __init__(self, engine):
        self.engine = engine

    @lru_cache(None)
    def words(self, length, total):
        if length == 0:
            return ((),) if total == 0 else ()
        if total < length:
            return ()
        result = []
        for degree in range(1, total - length + 2):
            for head in self.engine.monomials(degree):
                for tail in self.words(length - 1, total - degree):
                    result.append((head,) + tail)
        return tuple(result)

    @lru_cache(None)
    def basis(self, bottom, top, length, total):
        if length < 0:
            return ()
        return tuple(
            (n, word)
            for n in range(bottom, top + 1)
            for word in self.words(length, total - 2 * (n - bottom))
        )

    @lru_cache(None)
    def differential(self, term, bottom):
        n, word = term
        result = set()
        for k, operation in self.engine.coaction(n, bottom):
            if operation != self.engine.Z:
                self.engine.toggle(result, (k, (operation,) + word))
        for i, operation in enumerate(word):
            for left, right in self.engine.coproduct(operation):
                if left != self.engine.Z and right != self.engine.Z:
                    self.engine.toggle(
                        result, (n, word[:i] + (left, right) + word[i + 1:])
                    )
        return frozenset(result)

    def dchain(self, chain, bottom):
        return parity_sum(self.differential(term, bottom) for term in chain)

    def columns(self, bottom, top, length, total):
        source = self.basis(bottom, top, length, total)
        target = self.basis(bottom, top, length + 1, total)
        index = {term: i for i, term in enumerate(target)}
        columns = []
        for term in source:
            derivative = self.differential(term, bottom)
            require(all(x in index for x in derivative), "Differential left its graded basis")
            columns.append(sum(1 << index[x] for x in derivative))
        return tuple(columns)

    def ext_dimensions(self, bottom, top, length, total):
        current = self.basis(bottom, top, length, total)
        incoming = self.basis(bottom, top, length - 1, total)
        for term in incoming:
            require(
                not self.dchain(self.differential(term, bottom), bottom),
                "Nonzero differential square in an Ext computation",
            )
        incoming_rank = rank_columns(self.columns(bottom, top, length - 1, total))
        outgoing_rank = rank_columns(self.columns(bottom, top, length, total))
        return {
            "dimension": len(current),
            "boundary_rank": incoming_rank,
            "differential_rank": outgoing_rank,
            "Ext_dimension": len(current) - incoming_rank - outgoing_rank,
        }


def replay(root):
    inputs = []
    for relative, expected in EXPECTED.items():
        payload = (root / relative).read_bytes()
        actual = hashlib.sha256(payload).hexdigest()
        require(actual == expected, "Input SHA256 mismatch: " + relative)
        inputs.append({"file": relative, "sha256": actual, "bytes": len(payload)})

    certificate = json.loads((root / CERTIFICATE).read_text())
    require(
        certificate["dependencies_sha256"]["c5_cobar_probe.py"] == EXPECTED[ENGINE],
        "Historical certificate names a different coproduct/coaction",
    )
    require(
        certificate["dependencies_sha256"]["c5_d0_probe.py"] == HISTORICAL_UNUSED_HELPER,
        "Unexpected historical-helper identifier",
    )
    sys.dont_write_bytecode = True
    spec = importlib.util.spec_from_file_location(
        "retained_mixed_c5_cobar", root / ENGINE
    )
    require(spec is not None and spec.loader is not None, "Cannot load retained cobar definitions")
    engine = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(engine)
    cobar = Cobar(engine)

    for bottom in (11, 13):
        engine.check_coassociative(bottom, 17)

    x2, x4, x8 = (2, 0, 0, 0), (4, 0, 0, 0), (8, 0, 0, 0)
    y2, x4y2, x2y2 = (0, 2, 0, 0), (4, 2, 0, 0), (2, 2, 0, 0)
    alpha = frozenset({
        (11, (x2, x4y2)), (11, (y2, y2)), (11, (x2y2, x4)),
        (12, (x2, x8)), (13, (x4, x4)),
    })
    expected_cycles = {
        "alpha": alpha,
        "eta_alpha": frozenset((n, word + (x2,)) for n, word in alpha),
        "bottom_nu_square_in_quotient": frozenset({(13, (x4, x4))}),
    }
    expected_sizes = {
        "alpha": (179, 23, 21),
        "eta_alpha": (1416, 317, 286),
        "bottom_nu_square_in_quotient": (44, 10, 8),
    }
    cycle_results = {}
    for name, expected_cycle in expected_cycles.items():
        record = certificate[name]
        bottom, top, length, total = (
            record["bottom"], record["top"], record["s"], record["t"]
        )
        current = cobar.basis(bottom, top, length, total)
        current_set = set(current)
        incoming = cobar.basis(bottom, top, length - 1, total)
        cycle = frozenset(nested_tuple(x) for x in record["cycle"])
        dual = frozenset(nested_tuple(x) for x in record["dual_certificate"])
        require(len(cycle) == len(record["cycle"]), name + ": repeated cycle terms")
        require(len(dual) == len(record["dual_certificate"]), name + ": repeated dual terms")
        require(cycle == expected_cycle, name + ": cycle differs from displayed formula")
        require(cycle <= current_set and dual <= current_set, name + ": invalid basis term")
        require(not cobar.dchain(cycle, bottom), name + ": claimed cycle is not closed")
        require(len(cycle & dual) % 2 == 1, name + ": dual does not detect the cycle")
        for term in incoming:
            derivative = cobar.differential(term, bottom)
            require(len(derivative & dual) % 2 == 0, name + ": dual detects a boundary")
            require(not cobar.dchain(derivative, bottom), name + ": differential square nonzero")
        incoming_rank = rank_columns(cobar.columns(bottom, top, length - 1, total))
        actual_sizes = len(current), len(incoming), incoming_rank
        require(actual_sizes == expected_sizes[name], name + ": wrong finite dimensions")
        require(
            actual_sizes == (
                record["C_dimension"], record["incoming_columns"], record["boundary_rank"]
            ),
            name + ": supplied dimensions do not match",
        )
        cycle_results[name] = {
            "s": length, "t": total, "chain_dimension": len(current),
            "incoming_columns_checked": len(incoming),
            "boundary_rank": incoming_rank, "cycle_terms": len(cycle),
            "dual_terms": len(dual), "cycle_closed": True,
            "dual_zero_on_all_boundaries": True,
            "dual_one_on_displayed_cycle": True,
            "differential_square_zero_on_incoming_columns": True,
        }

    ext_results = {}
    for name, bottom, top, length, total, expected_values in [
        ("X_Ext_1_11", 11, 17, 1, 11, (20, 0, 20, 0)),
        ("X_Ext_1_13", 11, 17, 1, 13, (28, 0, 28, 0)),
        ("X_Ext_2_12", 11, 17, 2, 12, (179, 21, 157, 1)),
    ]:
        actual = cobar.ext_dimensions(bottom, top, length, total)
        keys = ("dimension", "boundary_rank", "differential_rank", "Ext_dimension")
        require(tuple(actual[k] for k in keys) == expected_values, name + ": wrong ranks")
        require(
            all(actual[k] == certificate[name][k] for k in keys),
            name + ": ranks disagree with supplied certificate",
        )
        ext_results[name] = actual

    for name, bottom, top, total in [
        ("X_Ext_0_10", 11, 17, 10),
        ("X_Ext_0_12", 11, 17, 12),
        ("Y_Ext_0_7", 13, 17, 7),
    ]:
        current = cobar.basis(bottom, top, 0, total)
        require(
            set(current) == set(nested_tuple(x) for x in certificate[name]["basis"]),
            name + ": zero-bar basis disagreement",
        )
        actual = cobar.ext_dimensions(bottom, top, 0, total)
        require(actual["Ext_dimension"] == certificate[name]["dimension"] == 0,
                name + ": expected vanishing fails")
        ext_results[name] = actual

    return {
        "schema": "mixed-c5-eta-finite-replay-v1",
        "passed": True,
        "inputs": inputs,
        "coaction_checks": {"bottoms": [11, 13], "top": 17, "coassociative": True},
        "nonboundary_certificates": cycle_results,
        "ext_dimensions": ext_results,
        "historical_helper": {
            "name": "c5_d0_probe.py", "expected_sha256": HISTORICAL_UNUSED_HELPER,
            "used": False,
            "replacement": "Direct positive-word differential, basis and F2 rank implementation in this driver",
        },
        "scope": SCOPE,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1],
                        help="Publication repository root")
    args = parser.parse_args(argv)
    try:
        result = replay(args.root.resolve())
    except Exception as exc:
        print(json.dumps({"schema": "mixed-c5-eta-finite-replay-v1",
                          "passed": False, "error": str(exc), "scope": SCOPE},
                         indent=2, sort_keys=True))
        return 1
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
