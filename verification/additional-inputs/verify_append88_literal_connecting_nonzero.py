#!/usr/bin/env python3
"""Independent exact append88 primary/connecting nonvanishing certificate.

Only integer binomials and sparse F2 polynomial arithmetic are used. The action
is reconstructed from the original Thom numerator factors and exact univariate
Wu identities. No producer action, Tor rank, or normalizer implementation is
imported. Raw one-bars are retained; actual outer indices are twice the saved
half indices. Their coefficient differential needs no two-bar doubling rule.
"""
from functools import lru_cache
from math import comb
from pathlib import Path
import gzip
import hashlib
import json

ROOT = Path(__file__).parent
CAPS = (6, 10, 37, 193)
ZERO = (0, 0, 0, 0, 0, 0)


@lru_cache(None)
def C(n, k):
    if k < 0:
        return 0
    if n < 0:
        return comb(-n+k-1, k) & 1
    return (comb(n, k) & 1) if k <= n else 0


def V(n):
    return {j for j in range(n//2+1) if C(n-j, j)}


def S_univariate(support):
    out = set()
    for j in support:
        for k in range(j+1):
            if C(j, k):
                out.symmetric_difference_update({j+k})
    return out


def power_support(n, cut):
    return {j for j in range(cut+1) if C(n, j)}


def mul(p, q, degree=210):
    out = set()
    for x in p:
        for y in q:
            z = tuple(a+b for a, b in zip(x, y))
            if sum(z) <= degree and all(z[i] < CAPS[i] for i in range(4)):
                out.symmetric_difference_update({z})
    return out


def homog(p, degree):
    return {q for q in p if sum(q) == degree}


def shift_v(p, exponent):
    return {q[:4]+(q[4]+exponent, q[5]) for q in p}


def one_variable(support, variable):
    out = set()
    for a in support:
        q = list(ZERO)
        q[variable] = a
        out.add(tuple(q))
    return out


def linear_numerator(variable, exponent):
    # Builds (1+u+t)^exponent without a rational-action engine.
    out = {ZERO}
    for bit in range(exponent.bit_length()):
        a = 1 << bit
        if exponent & a:
            u = list(ZERO); u[variable] = a
            t = list(ZERO); t[5] = a
            out = mul(out, {ZERO, tuple(u), tuple(t)})
    return out


def raw_primary(p, degree):
    return {(degree-sum(q),)+q for q in p if sum(q) < degree}


def shift_chain_v(c, exponent):
    return {(q[0],)+q[1:5]+(q[5]+exponent, q[6]) for q in c}


def dual_value(a, y, w, t):
    # Original quotient x=z=r=0 has v=t and t177=0. For y increment<=1,
    # (1+y+t)^4 contributes only (1+t)^4, so the t exponent is t-153.
    if y != 1 or not (0 <= w <= 32 and 0 <= t < 177):
        return 0
    assert a+y+w+t == 210
    out = 0
    for ew, extra_t in ((0, 96), (32, 64)):
        out ^= C(w-193, 32-w-ew) * C(t-153+extra_t, 177-t)
    return out


def main():
    univariate_checks = []
    for n in (5, 9, 36, 78, 176, 192):
        actual = S_univariate(V(n))
        expected = power_support(n+1, n+1) ^ {n+1}
        assert actual == expected
        univariate_checks.append({'n': n, 'inputTerms': len(V(n)),
                                  'totalSquareTerms': len(actual)})
    px = {0, 2}; py = {1, 2, 3, 5}; pz = V(36); pw = V(192)
    for support, cap, factor in ((px, 6, {0}), (py, 10, {1}),
                                (pz, 37, {0}), (pw, 193, {0})):
        lhs = {j for j in S_univariate(support) if j < cap}
        rhs = {a+b for a in factor for b in power_support(cap, cap)
               if a+b < cap}
        assert lhs == rhs
    old = {(x,y,z,w,0,0) for x in px for y in py for z in pz for w in pw}
    assert len(old) == 1144 and max(map(sum, old)) == 121
    qold = {(0,1,0,0,0,0)}
    for variable, exponent in enumerate((2,4,18,96)):
        qold = mul(qold, linear_numerator(variable, exponent))
    assert max(map(sum, qold)) == 121
    r88 = linear_numerator(4, 88)
    qbase = mul(qold, r88)
    assert max(map(sum, qbase)) == 209
    qsmall = {q for q in qbase if sum(q) <= 33}
    inverse177 = one_variable(power_support(-177, 210), 4)
    gamma = homog(mul(qsmall, inverse177, 33), 33)
    p78 = mul(old, one_variable(V(78), 4))
    f33 = homog(p78, 33)
    assert len(f33) == 117
    source_s_square = one_variable(S_univariate(V(78)), 4)
    gamma_second = homog(mul(qsmall, source_s_square, 33), 33)
    assert gamma_second == gamma
    for j in range(34):
        assert int(j in S_univariate(V(78))) == C(-177, j)
    h33 = raw_primary(p78, 33)
    d_h33 = gamma_second ^ f33
    # Reconstruct the append176 rational factor directly, before using its
    # simplified v177 tail. This determines the entire degree210 differential.
    sv176 = S_univariate(V(176))
    append_series = set()
    for j in range(211):
        value = 0
        for k in sv176:
            value ^= C(-177, j-k)
        assert value == (int(j == 0) ^ C(-177, j-177))
        if value:
            append_series.add(j)
    full_d_q = homog(mul(qbase, one_variable(append_series, 4)), 210)
    assert full_d_q == shift_v(gamma, 177)
    assert all(q[4] >= 177 for q in full_d_q)
    # Literal low-chain reflection, reconstructed with exact integer binomials.
    v1200 = V(1200)
    for j in range(211):
        assert int(j in v1200) == (int(j in V(176)) ^ int(j-177 in V(78)))
    p176 = mul(old, one_variable(V(176), 4))
    mathsf_low = mul(old, one_variable({j for j in v1200 if j <= 210}, 4))
    q_lit = raw_primary(p176, 210)
    c040 = raw_primary(mathsf_low, 210)
    assert c040 == q_lit ^ shift_chain_v(h33, 177)
    assert homog(mathsf_low, 210) == shift_v(f33, 177)
    assert full_d_q ^ shift_v(d_h33, 177) == shift_v(f33, 177)
    # Complete coinvariant dual in the stable y,w quotient.
    hit_columns = 0
    for a in range(1, 34):
        for y in range(min(9, 33-a)+1):
            w = 33-a-y
            dy, dw = 1-y, 32-w
            value = C(y-6, dy)*C(w-97, dw) if dy >= 0 and dw >= 0 else 0
            assert value == 0
            hit_columns += 1
    target = (0,1,0,32,0,0)
    assert target in gamma and target in f33 and target not in d_h33
    assert C(96,32) == 1
    # Independent original-action scalar dual. All possible w increments are
    # included, not just the two w values that ultimately survive.
    power_entries = []
    full_single_entries = []
    powers = {1,2,4,8,16,32,64,128}
    for a in range(1,210):
        for w in range(33):
            t = 209-a-w
            if 0 <= t < 177 and dual_value(a,1,w,t):
                row = [a,1,w,t]
                full_single_entries.append(row)
                if a in powers:
                    power_entries.append(row)
    expected_power_entries = [[1,1,32,176],[2,1,32,175],[4,1,32,173],
                              [64,1,0,145],[128,1,0,81],[128,1,32,49]]
    assert power_entries == expected_power_entries
    raw_nonzero = []
    for row in sorted(q_lit):
        a,x,y,z,w,v,t = row
        if x == z == 0 and y <= 1 and w <= 32 and v+t < 177:
            if dual_value(a,y,w,v+t):
                raw_nonzero.append([a,w,v+t])
    assert len(raw_nonzero) == 9
    assert len(raw_nonzero) % 2 == 1
    # Preserve the rejected one-Sq1 shortcut for f33: the exact derivative has
    # first Thom class z+w, so the naive v176*f33 lift is not a cycle.
    sq1_f33 = set()
    for q in f33:
        for i, epsilon in enumerate((0,0,1,1,0,0)):
            if (q[i]+epsilon) % 2:
                out = list(q);out[i] += 1;out = tuple(out)
                if all(out[k] < CAPS[k] for k in range(4)):
                    sq1_f33.symmetric_difference_update({out})
    assert len(sq1_f33) == 277
    prior_path = ROOT.parent/'append600_audit/B433_INDEPENDENT_FULL_HIT_OBSTRUCTION.json'
    prior = json.loads(prior_path.read_text())
    assert f33 == {tuple(q)+(0,) for q in prior['fullSymbol']}
    payload = {
        'schema': 'gp-append88-literal-nonzero-exact-payload-v1',
        'coefficientCoordinates': ['x','y','z','w','v','t'],
        'rawBarFormat': ['halfOuterSquare','x','y','z','w','v','t'],
        'actualOuterSquareMultiplier': 2,
        'module': {'oldCaps':[6,10,37,193], 'physicalVCap':177,
                   'auxiliaryTCap':211, 'EulerRelation':'(v+t)^88'},
        'qLiteralRawBarsBeforeEulerReduction': sorted(q_lit),
        'CP040LowRawChainBeforeEulerReduction': sorted(c040),
        'R33_pV78_RawBarsInF': sorted(h33),
        'gamma33VT': sorted(gamma), 'f33VT': sorted(f33),
        'd_R33_pV78_VT': sorted(d_h33),
        'liftedLiteralDifferentialVT': sorted(full_d_q),
        'fullSingleSquareDualEntriesOnQuotient': full_single_entries,
        'normalizedPowerDualEntriesOnQuotient': power_entries,
        'rawLiteralDualContributions': raw_nonzero,
        'rejectedSimpleSq1Lift_f33DerivativeVT': sorted(sq1_f33),
        'nonzeroConclusion': 'literal physical append88 Euler primary has nonzero full first Tor class, detected by projective connecting class f33',
    }
    payload_path = ROOT/'APPEND88_LITERAL_PRIMARY_AND_CONNECTING_CERTIFICATE.json.gz'
    raw = (json.dumps(payload, separators=(',',':'), sort_keys=True)+'\n').encode()
    with payload_path.open('wb') as file:
        with gzip.GzipFile(filename='',mode='wb',fileobj=file,mtime=0) as zipped:
            zipped.write(raw)
    assert gzip.decompress(payload_path.read_bytes()) == raw
    proof_path = ROOT/'LITERAL_APPEND88_PRIMARY_HAS_NONZERO_PROJECTIVE_CONNECTING_CLASS.md'
    historical = ROOT.parent/'append600_audit/sources/INDEPENDENT_ADEM_WU_EDGE_AND_FROBENIUS_CORRECTION.md'
    receipt = {
        'schema':'gp-append88-literal-nonzero-independent-receipt-v1',
        'passed':True, 'fullSteenrodFirstTorNonvanishing':True,
        'halfInternalDegree':210, 'actualInternalDegree':420,
        'connectingSourceHalfDegree':33,
        'oldSymbolMonomials':len(old), 'oldTotalSquareMonomials':len(qold),
        'oldMaximumDegree':121, 'firstWuSummandMaximumDegree':209,
        'univariateWuIdentityChecks':univariate_checks,
        'rationalAppendSeriesDegreesChecked':[0,210],
        'gamma33Terms':len(gamma), 'f33Terms':len(f33),
        'literalRawOneBars':len(q_lit), 'CP040LowRawOneBars':len(c040),
        'R33_pV78_RawOneBars':len(h33),
        'completeLowChainReflectionIdentity':True,
        'reflectionDegreesChecked':[0,210],
        'liftedDifferentialEqualsV177Gamma':True,
        'gammaPlusF33EqualsCompleteR33Differential':True,
        'CP040LowChainDifferentialEqualsV177F33':True,
        'detectorPositiveSquareSourceColumns':hit_columns,
        'detectorKillsEntirePositiveAugmentationIdeal':True,
        'detectorOnGamma':1, 'detectorOnF33':1,
        'sixNormalizedPowerEntries':power_entries,
        'fullSingleSquareDualEntryCount':len(full_single_entries),
        'rawLiteralDualContributions':raw_nonzero, 'rawLiteralDualPairing':1,
        'f33Sq1DerivativeTerms':len(sq1_f33),
        'payloadSha256':hashlib.sha256(payload_path.read_bytes()).hexdigest(),
        'payloadBytes':payload_path.stat().st_size,
        'proofSha256':hashlib.sha256(proof_path.read_bytes()).hexdigest(),
        'verifierSha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'priorF33CertificateSha256':hashlib.sha256(prior_path.read_bytes()).hexdigest(),
        'CP040EdgeAuditSha256':hashlib.sha256(historical.read_bytes()).hexdigest(),
        'scope':'Nonzero literal physical append88 primary and exact CP040 low-source identification. The corrected gluing target, full append600 primary, actual spherical realization, and cofinal gates are not settled.',
    }
    (ROOT/'APPEND88_LITERAL_PRIMARY_NONZERO_RECEIPT.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2))


if __name__ == '__main__':
    main()
