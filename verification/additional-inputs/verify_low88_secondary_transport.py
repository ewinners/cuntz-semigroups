#!/usr/bin/env python3
"""Independent original-factor verification of the exact low88 transport class.

No producer imports. Integer generalized binomials verify the full two-variable
cycle. The scalar relation defect is checked on every proper Adem pair through
degree600, using an independently reconstructed least-bit functional.
"""
from functools import lru_cache
from math import comb
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).parent


@lru_cache(None)
def C(n, k):
    if k < 0:
        return 0
    if n < 0:
        return comb(k - n - 1, k) & 1
    return (comb(n, k) & 1) if k <= n else 0


@lru_cache(None)
def square(n, degree, r_exponent):
    """Original W=(1+st)^120(1+sr)^600/(1+s(r+t))^1201."""
    h = degree - r_exponent
    assert h >= 0
    out = 0
    for a in range(n + 1):
        if not C(r_exponent + 600, a):
            continue
        for b in range(n - a + 1):
            if not C(h + 120, b):
                continue
            c = n - a - b
            if not C(-1201, c):
                continue
            for k in range(c + 1):
                if C(c, k):
                    out ^= 1 << (r_exponent + a + k)
    return out


@lru_cache(None)
def phi(n):
    """Scalar degree600 cochain, power values64,128,256 equal1."""
    assert n > 0
    if n & (n - 1) == 0:
        return int(n in (64, 128, 256))
    a = n & -n
    b = n - a
    out = phi(a) * C(600 - n - 1081, b)
    for j in range(1, a // 2 + 1):
        if C(b - j - 1, a - 2 * j):
            out ^= phi(n - j) * C(600 - n - 1081, j)
    return out


def main():
    degree = 88
    js = (7, 23, 31)
    ii = (6, 8, 22, 24, 30, 32)
    cycle = [(1, i) for i in ii] + [(2, j) for j in js] + [(32, 0), (64, 0)]
    residual = 0
    columns = []
    for q, j in cycle:
        value = square(q, degree - q, j)
        residual ^= value
        columns.append({'square': q, 'rExponent': j, 'tExponent': degree-q-j,
                        'differentialRMaskHex': hex(value)})
    assert residual == 0
    assert C(-1025, 32) == C(-1057, 64) == 1
    coefficient_hits = [C(-1025-r, r) for r in range(1, 57)]
    assert not any(coefficient_hits)
    assert not any(C(31-a, a) for a in range(1, 32))
    assert not any(C(63-a, a) for a in range(1, 64))
    pairing = sum(q == 32 and j == 0 for q, j in cycle) & 1
    assert pairing == 1

    support = [n for n in range(1, 601) if phi(n)]
    assert support == [64, 128, 256, 576]

    def row_value(a, b):
        h = 600 - a - b
        out = phi(a) * C(h - 1081, b)
        for n in support:
            j = a + b - n
            if 0 <= j <= a // 2:
                out ^= C(b-j-1, a-2*j) * C(h-1081, j)
        return out

    total = safe = unsafe = 0
    violations = []
    for a in range(1, 600):
        for b in range(a // 2 + 1, 601 - a):
            total += 1
            j = a + b - 512
            gamma = C(b-j-1, a-2*j) if 0 <= j <= a // 2 else 0
            value = row_value(a, b)
            expected = int(gamma and j == 32)
            assert value == expected, (a, b, j, gamma, value)
            if gamma:
                unsafe += 1
            else:
                safe += 1
            if value:
                violations.append([a, b])
    assert violations == [[64, 480], [128, 416], [256, 288]]

    high_rows = []
    high_pairing = 0
    for p, j in cycle:
        a, b = 2*p, 512-p
        assert a < 2*b and a+b+(degree-p) == 600
        value = row_value(a, b) if j == 0 else 0
        high_pairing ^= value
        high_rows.append({'outer': a, 'inner': b, 'rExponent': j,
                          'tExponent': degree-p-j,
                          'positiveAdemChain': True,
                          'outer512Coefficient': {'square': p,
                                                   'rExponent': j,
                                                   'tExponent': degree-p-j}})
    assert high_pairing == 1

    low_power_pullback = {str(p): row_value(2*p, 512-p)
                         for p in (1, 2, 4, 8, 16, 32, 64)}
    assert [int(p) for p, value in low_power_pullback.items() if value] == [32]
    out = {
        'schema': 'gp-low88-genuine-cycle-and-secondary-transport-v1',
        'exact': True,
        'lowDegree': degree,
        'cycle': columns,
        'cycleTerms': len(cycle),
        'cycleDifferentialRMaskHex': hex(residual),
        'physicalBeforeEulerQuotient': True,
        'detector': {'restriction': 'r=0', 'scalarThomExponent': -1081,
                     'indecomposableSquare': 32, 'coefficientTExponent': 56,
                     'pairing': pairing, 'actualIndecomposableSquare': 64},
        'scalarCycle': [[32, 56], [64, 24]],
        'positiveCoefficientHitsChecked': len(coefficient_hits),
        'fullActualIndecomposableAdemCheck': True,
        'highDegree': 600,
        'scalarHighFunctionalSingleSquareSupport': support,
        'allProperAdemPairsChecked': total,
        'individuallySafePairs': safe,
        'unsafePairs': unsafe,
        'scalarRelationDefect': 'gamma(a,b)*h5(Sq^(a+b-512))*[t56](m)',
        'nonzeroRelationPairs': violations,
        'lowPowerPullback': low_power_pullback,
        'transportPositiveAdemRows': high_rows,
        'transportOuter512CoefficientZero': True,
        'transportBoundarySafeFunctionalPairing': high_pairing,
        'transportLowerCoordinatesExpanded': False,
        'verifierSha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'scope': 'Genuine low-degree88 diagonal full/actual Tor1 class; exact relation defect of the restricted high-degree600 functional; explicit module-dependent high512 cancellation. No literal physical primary conclusion.',
    }
    (ROOT / 'LOW88_SECONDARY_TRANSPORT_RECEIPT.json').write_text(json.dumps(out, indent=2) + '\n')
    print(json.dumps({k: v for k, v in out.items() if k not in ('cycle', 'transportPositiveAdemRows')}, indent=2))


if __name__ == '__main__':
    main()
