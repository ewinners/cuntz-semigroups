"""Standalone, literal full-Steenrod replay of the projected multiplicity-96 certificate.

No producer modules, recovered operation tables, elimination state, or terminal
residual are imported. The action expands the original two numerator roots and
uses integer binomial coefficients. The final check evaluates the entire
expanded positive two-chain in the actual Steenrod algebra.
"""
from pathlib import Path
from functools import lru_cache
from math import comb
import hashlib
import json
import time

ROOT = Path(__file__).resolve().parents[2]
DATA = Path(__file__).resolve().parent / "point96-inputs"
OUT = ROOT / "build/auxiliary/point96"
DEGREE = 99
CAPS = (6, 193, 100)
START = time.monotonic()


def parity(n, k):
    if k < 0:
        return 0
    if n < 0:
        return comb(k - n - 1, k) & 1
    return (comb(n, k) & 1) if k <= n else 0


def toggle(s, x):
    if x in s:
        s.remove(x)
    else:
        s.add(x)


def load(name, bars):
    path = DATA / (name + ".json")
    rows = [tuple(r) for r in json.loads(path.read_text())]
    assert len(rows) == len(set(rows))
    for row in rows:
        assert len(row) == bars + 3 and all(i > 0 for i in row[:bars])
        assert all(0 <= i < cap for i, cap in zip(row[bars:], CAPS))
        assert sum(row) == DEGREE
    return frozenset(rows)


# Direct expansion of (1+x+t)^2 (1+w+t)^96, before denominator or
# coefficient Cartan factors. Keeping these uncombined roots makes this
# evaluator independent of the producer's signed-exponent branch formula.
NUMERATOR = {(0, 0, 0)}
for choices in (((0, 0, 0), (2, 0, 0), (0, 0, 2)),
                ((0, 0, 0), (0, 32, 0), (0, 0, 32)),
                ((0, 0, 0), (0, 64, 0), (0, 0, 64))):
    nxt = set()
    for a in NUMERATOR:
        for b in choices:
            toggle(nxt, tuple(x + y for x, y in zip(a, b)))
    NUMERATOR = nxt


@lru_cache(None)
def sq(n, monomial):
    if n < 0:
        return frozenset()
    if n == 0:
        return frozenset((monomial,))
    i, l, e = monomial
    answer = set()
    for dx, dw, dt in NUMERATOR:
        rem = n - dx - dw - dt
        if rem < 0 or i + dx >= CAPS[0] or l + dw >= CAPS[1]:
            continue
        for ax in range(min(rem, CAPS[0] - i - dx - 1) + 1):
            if not parity(i - 6, ax):
                continue
            for aw in range(min(rem - ax, CAPS[1] - l - dw - 1) + 1):
                at = rem - ax - aw
                if e + dt + at >= CAPS[2]:
                    continue
                if parity(l - 193, aw) and parity(e, at):
                    toggle(answer, (i + dx + ax, l + dw + aw, e + dt + at))
    return frozenset(answer)


def product(a, b):
    """Admissible-basis product Sq^a Sq^b over the actual or halved algebra."""
    assert a > 0 and b > 0
    if a >= 2 * b:
        return frozenset(((a, b),))
    terms = set()
    for j in range(a // 2 + 1):
        if parity(b - j - 1, a - 2 * j):
            toggle(terms, (a + b - j, j) if j else (a + b,))
    return frozenset(terms)


def d2(chain, actual=False):
    answer = set()
    for a, b, i, l, e in chain:
        m = (i, l, e)
        for word in product(a, b):
            toggle(answer, (word, m))
        if not actual or b % 2 == 0:
            for target in sq(b // 2 if actual else b, m):
                toggle(answer, ((a,), target))
    return answer


def first(rows, actual=False):
    return {((2 * a if actual else a,), (i, l, e)) for a, i, l, e in rows}


@lru_cache(None)
def H(n, m):
    if n & (n - 1) == 0:
        return frozenset()
    a = n & -n
    b = n - a
    out = {(a, b, *m)}
    for j in range(1, a // 2 + 1):
        if parity(b - j - 1, a - 2 * j):
            toggle(out, (n - j, j, *m))
            for target in sq(j, m):
                out.symmetric_difference_update(H(n - j, target))
    return frozenset(out)


def L(a, b, m):
    assert a < 2 * b
    out = {(a, b, *m)}
    for target in sq(b, m):
        out.symmetric_difference_update(H(a, target))
    for j in range(a // 2 + 1):
        if parity(b - j - 1, a - 2 * j):
            if j:
                toggle(out, (a + b - j, j, *m))
            for target in sq(j, m):
                out.symmetric_difference_update(H(a + b - j, target))
    return out


def lift(chain):
    out = set()
    correction_occurrences = 0
    for a, b, i, l, e in chain:
        toggle(out, (2 * a, 2 * b, i, l, e))
        if a < 2 * b:
            for j in range((a - 1) // 2 + 1):
                if parity(b - j - 1, a - 2 * j - 1):
                    correction_occurrences += 1
                    toggle(out, (2 * a + 2 * b - 2 * j - 1, 2 * j + 1, i, l, e))
    return out, correction_occurrences


def save_tuples(name, rows):
    text = json.dumps(sorted(rows), separators=(",", ":"))
    path = OUT / name
    path.write_text(text)
    return {"path": str(path.relative_to(ROOT)), "terms": len(rows),
            "bytes": path.stat().st_size, "sha256": hashlib.sha256(text.encode()).hexdigest()}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    base = load("base_ordinary_chain", 2)
    primary = load("physical_primary", 1)
    tail = load("original_tail", 1)
    rows = load("final_wall_rows", 2)
    expected = set()
    for k in range(97):
        if parity(192 - k, k):
            for i in (0, 2):
                expected.add((99 - i - k, i, k, 0))
    assert primary == expected, "Wrong primary: independent Wu formula disagrees"
    base_residual = d2(base) ^ first(primary) ^ first(tail)
    assert not base_residual, ("Base identity failure", sorted(base_residual)[:8])
    print(json.dumps({"phase": "independent original-root base identity", "passed": True,
                      "base_terms": len(base), "primary_terms": len(primary), "tail_terms": len(tail)}), flush=True)
    chain = set(base)
    for n, i, l, e in tail:
        chain.symmetric_difference_update(H(n, (i, l, e)))
    for a, b, i, l, e in rows:
        chain.symmetric_difference_update(L(a, b, (i, l, e)))
    assert all(a > 0 and b > 0 and a + b + i + l + e == DEGREE
               for a, b, i, l, e in chain)
    half_residual = d2(chain) ^ first(primary)
    assert not half_residual, ("Halved literal boundary failure", sorted(half_residual)[:8])
    actual, corrections = lift(chain)
    assert all(a > 0 and b > 0 and a + b + 2 * (i + l + e) == 2 * DEGREE
               for a, b, i, l, e in actual)
    actual_residual = d2(actual, actual=True) ^ first(primary, actual=True)
    assert not actual_residual, ("Actual literal boundary failure", sorted(actual_residual)[:8])
    dprimary = set()
    for a, i, l, e in primary:
        dprimary.symmetric_difference_update(sq(a, (i, l, e)))
    assert not dprimary
    rec = {"schema": "gp-root-independent-point96-literal-full-A-replay-v1",
           "all_checks_passed": True, "half_internal_degree": DEGREE,
           "actual_internal_degree": 2 * DEGREE, "caps": CAPS,
           "numerator_root_expansion_terms": len(NUMERATOR),
           "base_terms": len(base), "primary_terms": len(primary), "original_tail_terms": len(tail),
           "wall_rows": len(rows), "base_identity_residual": len(base_residual),
           "halved_boundary_residual": len(half_residual), "actual_boundary_residual": len(actual_residual),
           "primary_module_boundary": len(dprimary), "odd_correction_occurrences": corrections,
           "halved_literal_certificate": save_tuples("POINT96_LITERAL_HALF_TWO_CHAIN.json", chain),
           "actual_literal_certificate": save_tuples("POINT96_LITERAL_ACTUAL_TWO_CHAIN.json", actual),
           "square_action_cache": str(sq.cache_info()),
           "elapsed_seconds": time.monotonic() - START,
           "independence": "No producer imports or operation tables, no recovered active states, no final full-module residual. Integer binomial expansion of original roots and direct actual Adem boundary on a fully materialized two-chain.",
           "scope": "Full original x,w,t module for the single96 critical point; the geometric comparison is a separately retained theorem."}
    rec["verifier_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (OUT / "INDEPENDENT_POINT96_LITERAL_REPLAY.json").write_text(json.dumps(rec, indent=2))
    print(json.dumps(rec), flush=True)


if __name__ == "__main__":
    main()
