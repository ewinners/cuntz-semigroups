#!/usr/bin/env python3
"""Independent original-action Tor1 audit for E512 tensor T120 in degree600.

The only imported action is the previously independent integer-binomial
reference. No diagonal producer or rank routine is imported. The two-cell
cross action and its power normalizer are implemented directly here.
"""
from functools import lru_cache
from pathlib import Path
import hashlib
import json
import sys
import time

ROOT = Path(__file__).parent
REFERENCE = ROOT.parent / 'append600_audit'
sys.path.insert(0, str(REFERENCE))
from independent_w32_seven_layer_replay import C, bits, square, multiply

D = 600
Q = 512
E = D - Q
CAP = 600
POWERS = tuple(1 << k for k in range(10))
OFF = {}
LABELS = []
DIM = 0
for p in POWERS:
    for cell in (0, 1):
        degree = D - p - cell * Q
        if degree < 0:
            continue
        OFF[p, cell] = DIM
        for j in range(min(CAP, degree + 1)):
            LABELS.append((p, cell, j))
            DIM += 1
CODIM_U = min(CAP, D + 1)


def action(n, degree, cell, j):
    out = [(cell, square(n, degree, j, 120))]
    if cell == 0 and n >= Q:
        out.append((1, square(n - Q, degree, j, 120)))
    return out


@lru_cache(None)
def norm(n, cell, j):
    if n in POWERS:
        return 1 << (OFF[n, cell] + j)
    a = n & -n
    b = n - a
    degree = D - n - cell * Q
    out = 0
    for target, poly in action(b, degree, cell, j):
        out ^= poly << OFF[a, target]
    for r in range(1, a // 2 + 1):
        if C(b-r-1, a-2*r):
            for target, poly in action(r, degree, cell, j):
                for k in bits(poly):
                    out ^= norm(n-r, target, k)
    return out


def norm_poly(n, cell, poly):
    if not poly:
        return 0
    if n in POWERS:
        return poly << OFF[n, cell]
    out = 0
    for j in bits(poly):
        out ^= norm(n, cell, j)
    return out


def row(a, b, cell, j):
    degree = D - a - b - cell * Q
    assert degree >= j >= 0
    bars = {(a, b)}
    for r in range(1, a // 2 + 1):
        if C(b-r-1, a-2*r):
            bars.symmetric_difference_update({(a+b-r, r)})
    products = set()
    out = 0
    for u, v in bars:
        products.symmetric_difference_update(multiply(u, v))
        for target, poly in action(v, degree, cell, j):
            out ^= norm_poly(u, target, poly)
    assert all(len(w) == 1 for w in products)
    for (n,) in products:
        out ^= norm(n, cell, j)
    return out


def insert(v, piv):
    while v:
        k = v.bit_length() - 1
        if k in piv:
            v ^= piv[k]
        else:
            piv[k] = v
            return True
    return False


def main():
    start = time.time()
    dcols = []
    piv = {}
    for p, cell, j in LABELS:
        degree = D - p - cell * Q
        value = 0
        for target, poly in action(p, degree, cell, j):
            value ^= poly << (CODIM_U if target else 0)
        dcols.append(value)
        insert(value, piv)
    kernel = DIM - len(piv)
    assert DIM == 5483 and len(piv) == 689 and kernel == 4794
    print(json.dumps({'stage': 'differential', 'dimension': DIM,
                      'differentialRank': len(piv), 'kernel': kernel,
                      'seconds': time.time()-start}), flush=True)

    detector = 0
    for p in (64, 128, 256):
        detector ^= 1 << OFF[p, 0]
    detector ^= 1 << OFF[32, 1]
    cycle = 0
    low_terms = [(1, i) for i in (6, 8, 22, 24, 30, 32)]
    low_terms += [(2, j) for j in (7, 23, 31)] + [(32, 0), (64, 0)]
    for p, j in low_terms:
        cycle ^= 1 << (OFF[p, 1] + j)
    diff = 0
    for k in bits(cycle):
        diff ^= dcols[k]
    assert diff == 0 and (cycle & detector).bit_count() & 1

    @lru_cache(None)
    def scalar_phi(n, cell):
        if n in POWERS:
            return int(n in (64, 128, 256)) if cell == 0 else int(n == 32)
        a = n & -n
        b = n - a
        h = D - n - cell * Q
        out = scalar_phi(a, cell) * C(h-1081, b)
        if cell == 0 and b >= Q:
            out ^= scalar_phi(a, 1) * C(h-1081, b-Q)
        for r in range(1, a // 2 + 1):
            if C(b-r-1, a-2*r):
                out ^= scalar_phi(n-r, cell) * C(h-1081, r)
                if cell == 0 and r >= Q:
                    out ^= scalar_phi(n-r, 1) * C(h-1081, r-Q)
        return out

    support = {cell: [n for n in range(1, D-cell*Q+1) if scalar_phi(n, cell)]
               for cell in (0, 1)}
    assert support == {0: [64, 128, 256, 544, 576], 1: [32]}
    pairs_checked = [0, 0]
    for cell in (0, 1):
        limit = D-cell*Q
        for a in range(1, limit):
            for b in range(a//2+1, limit-a+1):
                h = limit-a-b
                value = scalar_phi(a, cell) * C(h-1081, b)
                if cell == 0 and b >= Q:
                    value ^= scalar_phi(a, 1) * C(h-1081, b-Q)
                for n in support[cell]:
                    j = a+b-n
                    if 0 <= j <= a//2:
                        value ^= C(b-j-1, a-2*j) * C(h-1081, j)
                if cell == 0:
                    for n in support[1]:
                        j = a+b-n
                        if Q <= j <= a//2:
                            value ^= C(b-j-1, a-2*j) * C(h-1081, j-Q)
                assert value == 0, (cell, a, b)
                pairs_checked[cell] += 1
    print(json.dumps({'stage': 'full_scalar_Adem', 'pairs': pairs_checked,
                      'support': support, 'seconds': time.time()-start}), flush=True)

    boundaries = {}
    chosen = []
    digest = hashlib.sha256()
    base_source = REFERENCE / 'safe256_rank_band/T120_D600_SAFE256_RANK_CERTIFICATE.json'
    base = json.loads(base_source.read_text())['selectedIndependentSafeRows']
    bank = [(a, b, 0, j) for a, b, j in base]
    for p in POWERS:
        if p <= E:
            bank.extend((2*p, Q-p, 0, j) for j in range(E-p+1))
    low_powers = [p for p in POWERS if p <= E]
    for p in low_powers:
        if 2*p <= E:
            bank.extend((p, p, 1, j) for j in range(E-2*p+1))
    for L in reversed(low_powers):
        for p in low_powers:
            if p < L//2 and L+p <= E:
                bank.extend((2*p, L-p, 1, j) for j in range(E-L-p+1))
    for a, b, cell, j in bank:
        value = row(a, b, cell, j)
        differential = 0
        for k in bits(value):
            differential ^= dcols[k]
        assert differential == 0
        assert ((value & detector).bit_count() & 1) == 0
        if insert(value, boundaries):
            chosen.append((a, b, cell, j))
            digest.update(f'{a},{b},{cell},{j}:{value:x}\n'.encode())
        if len(boundaries) == kernel-1:
            break
    assert len(boundaries) == kernel-1, (len(boundaries), kernel)
    out = {
        'schema': 'gp-two-cell-relative-model-independent-rank-v1',
        'exact': True, 'highPower': Q, 'degree': D, 'lowDegree': E,
        'module': 'E512 tensor T120; Sq512(u)=v, with full Hopf tensor action',
        'normalizedOneBarCoordinates': DIM, 'differentialRank': len(piv),
        'kernelDimension': kernel, 'positiveBoundaryRank': len(boundaries),
        'exactTor1Dimension': 1,
        'fullScalarAdemPairsCheckedByCell': pairs_checked,
        'fullSingleSquareDetectorSupportByCell': support,
        'normalizedPowerDetector': {'u': [64, 128, 256], 'v': [32]},
        'detectedCycle': {'cell': 'v', 'lowOneBars': low_terms,
                          'differentialZero': True, 'pairing': 1},
        'selectedIndependentPositiveRows': chosen,
        'positiveRowsUseFullMultiplicationFaces': True,
        'boundaryDigestSha256': digest.hexdigest(),
        'baseSafeCertificateSha256': hashlib.sha256(base_source.read_bytes()).hexdigest(),
        'referenceActionSha256': hashlib.sha256((REFERENCE/'independent_w32_seven_layer_replay.py').read_bytes()).hexdigest(),
        'verifierSha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'seconds': time.time()-start,
        'scope': 'Exact ordinary algebraic Tor1 for the two-cell tensor module in degree600. No realization of E512 by a Hopf-invariant-one spectrum and no literal primary conclusion.',
    }
    (ROOT/'TWO_CELL_RELATIVE_MODEL_RECEIPT.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps({k: v for k, v in out.items() if k != 'selectedIndependentPositiveRows'}, indent=2), flush=True)


if __name__ == '__main__':
    main()
