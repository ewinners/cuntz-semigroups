#!/usr/bin/env python3
"""Test only the tmf first-invariant restriction of the appended-eight witness.

After exact degree halving, A(2) restriction is A(1) restriction.  The actual
low operations preserve x=t=0, with no mixing into or out of this block.
This solves only the degree-26 Sq1/Sq2 gauge system.  No resolution is built.
"""
from pathlib import Path
from math import comb
import hashlib
import json

ROOT = Path(__file__).resolve().parents[2]
SOURCE = Path(__file__).with_name("APPENDED_EIGHT_PRIMARY_SMALL_QUOTIENT.json")
EXPECTED = "b35585ac8ca20efa14b020f582d5b6a6300383b07edf931e3cca2b70ce3fe103"
assert hashlib.sha256(SOURCE.read_bytes()).hexdigest() == EXPECTED
source = json.loads(SOURCE.read_text())
assert source["weights"] == [4, 10, 8]
assert source["witness_primary_value"] == 1
assert source["nonzero_extension_witness"] == [
    {"Sq": 1, "monomial": [0, 5, 20]},
    {"Sq": 4, "monomial": [0, 5, 17]},
    {"Sq": 16, "monomial": [0, 5, 5]},
]
N = 26
LIMITS = (9, 20, 16)
TWIST = (-6, -11, -9)

def monomials(d):
    return [(y, z, w)
            for y in range(LIMITS[0] + 1)
            for z in range(LIMITS[1] + 1)
            for w in [d-y-z] if 0 <= w <= LIMITS[2]]

def parity_binom(n, k):
    if k < 0:
        return 0
    if n < 0:
        return comb(k-n-1, k) & 1
    return (comb(n, k) & 1) if k <= n else 0

TOP = monomials(N)
INDEX = {v: j for j, v in enumerate(TOP)}

def square(a, v):
    answer = 0
    for i in range(a + 1):
        for j in range(a-i+1):
            shifts = (i, j, a-i-j)
            target = tuple(v[q] + shifts[q] for q in range(3))
            if target not in INDEX:
                continue
            coefficient = 1
            for q in range(3):
                coefficient &= parity_binom(v[q] + TWIST[q], shifts[q])
            if coefficient:
                answer ^= 1 << INDEX[target]
    return answer

# These squares are the genuine full module's low squares, restricted to x=t=0.
# The full twist has w1=z+w and w2=y^2+w^2+zw, with no x or t term.
rows = []
for a in (1, 2):
    for v in monomials(N-a):
        value = int(a == 1 and v == (5, 20, 0))
        rows.append((square(a, v), value, a, v))

basis = {}
contradiction = None
for j, (mask, value, a, v) in enumerate(rows):
    trace = 1 << j
    while mask:
        pivot = mask.bit_length()-1
        if pivot not in basis:
            basis[pivot] = (mask, value, trace)
            break
        bm, bv, bt = basis[pivot]
        mask ^= bm
        value ^= bv
        trace ^= bt
    if not mask and value:
        contradiction = trace
        break

report = {
    "scope": __doc__,
    "original_weights": [4, 10, 8],
    "enlarged_factor": 1,
    "original_degree": 52,
    "halved_degree": N,
    "restriction": "original A(2), equivalently halved A(1)",
    "retained_variables": ["y", "z", "w"],
    "discarded_block": "x=t=0; its complementary ideal is stable under Sq1 and Sq2",
    "limits": LIMITS,
    "twist_exponents": TWIST,
    "full_low_Thom_squares": {"Sq1": "z+w", "Sq2": "y^2+w^2+zw"},
    "top_monomial_count": len(TOP),
    "low_operation_equation_count": len(rows),
    "constraint_rank": len(basis),
    "splits_over_A1": contradiction is None,
}
if contradiction is None:
    solution = 0
    for p in sorted(basis):
        mask, value, trace = basis[p]
        if value ^ ((mask & solution).bit_count() & 1):
            solution |= 1 << p
    assert all(((mask & solution).bit_count() & 1) == value
               for mask, value, a, v in rows)
    report["splitting_gauge_support"] = [TOP[j] for j in range(len(TOP))
                                        if (solution >> j) & 1]
    report["conclusion"] = "The pulled-back full extension is zero after tmf-unit first-invariant restriction, although its full primary value is one."
else:
    chosen = [j for j in range(len(rows)) if (contradiction >> j) & 1]
    total = 0
    value = 0
    for j in chosen:
        total ^= rows[j][0]
        value ^= rows[j][1]
    assert total == 0 and value == 1
    report["A1_zero_relation_certificate"] = [
        {"Sq": rows[j][2], "monomial": rows[j][3], "witness_top_coefficient": rows[j][1]}
        for j in chosen]
    report["certificate_module_sum_zero"] = True
    report["certificate_witness_value"] = value
    report["conclusion"] = "The pulled-back full extension has nonzero tmf-unit first invariant. This does not prove permanence."
report["source"] = {"path": str(SOURCE.relative_to(ROOT)), "sha256": EXPECTED}
report["script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
OUT = ROOT / "build/auxiliary/APPENDED_EIGHT_ACTUAL_TMF_FIRST_RESTRICTION.json"
OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps({"splits_over_A1": report["splits_over_A1"],
                  "equations": len(rows), "top_monomials": len(TOP),
                  "certificate_length": len(report.get("A1_zero_relation_certificate", [])),
                  "gauge_size": len(report.get("splitting_gauge_support", [])),
                  "out": str(OUT),
                  "sha256": hashlib.sha256(OUT.read_bytes()).hexdigest()}, indent=2))

