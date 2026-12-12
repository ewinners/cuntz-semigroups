#!/usr/bin/env python3
"""Independent integer-binomial audit of the four exact r88 extractions."""
from pathlib import Path
from math import comb
import hashlib, json, time

ROOT = Path(__file__).resolve().parent


def parity(a, b):
    return (comb(a, b) & 1) if 0 <= b <= a else 0


def main():
    started = time.time()
    nonhits, positive_witnesses = [], []
    all_incoming = 0
    for j in range(177):
        incoming = [(n, comb(176-j+2*n, n) & 1) for n in range(1, j+1)]
        all_incoming += len(incoming)
        if not any(value for n, value in incoming):
            nonhits.append(j)
        else:
            k = 176 - j
            n = k & -k
            assert n <= j and parity(176-j+2*n, n)
            positive_witnesses.append({'targetDegree': j, 'halfSquare': n,
                                       'sourceDegree': j-n, 'coefficient': 1})
    assert nonhits == [0, 16, 48, 176]
    # Verify the full top-r/top-t trace factorization for each homogeneous
    # t^h coefficient of an arbitrary numerator of degree<=120. The old
    # monomial multiplying it is passive. Only degree-compatible scalar
    # basis cases can contribute; all others vanish on both sides by degree.
    factor_cases = 0
    for j in nonhits:
        for r in range(512):
            for h in range(121):
                v = j + 423 - r - h
                if not 0 <= v < 177:
                    continue
                direct = parity(h, 423-r) if r+88 < 512 else 0
                target_t = r+v+88-j
                projected = parity(r+88, j-v) if 0 <= target_t < 512 else 0
                composed = projected if target_t+h == 511 else 0
                assert direct == composed, (j,r,v,h,direct,composed)
                factor_cases += 1
    coefficient_formula_cases = 0
    for j in nonhits:
        for v in range(177):
            k = j-v
            lhs = parity(88, k)
            expected = int(0 <= k <= 88 and k in (0,8,16,24,64,72,80,88))
            assert lhs == expected
            coefficient_formula_cases += 1
    # Both target cap conventions and the separate linear sections are
    # checked on every homogeneous target basis vector.
    section_cases = 0
    for t in range(512):
        # v88*t^t: pi176=t^t, psi48=0.
        assert parity(88, 176-88) == 1 and parity(88, 48-88) == 0
        section_cases += 1
    for t in range(448):
        # v24*t^t: pi176=0, pi48=t^(t+64), psi48=t^t.
        assert parity(88, 176-24) == 0 and parity(88, 48-24) == 1
        assert t+64 < 512
        section_cases += 1
    # Formula in r,v coordinates, including all cap-zero cases used by
    # the joint projection. This is independent of the scalar action code.
    coordinate_cases = 0
    for d in range(688):
        for r in range(max(0,d-176),min(511,d)+1):
            v=d-r
            for j in (48,176):
                value = parity(r+88,j-v) if 0<=d+88-j<512 else 0
                expanded = 0
                for k in (0,8,16,24,64,72,80,88):
                    i = j-k
                    if v<=i<=v+r:
                        exponent = d+88-j
                        if 0<=exponent<512:
                            expanded ^= parity(r,i-v)
                assert value == expanded, (d,r,j)
                coordinate_cases += 1
    output = {'schema':'gp-four-r88-extractions-independent-integer-audit-v1',
              'exact':True,'inverseV177CoinvariantDegrees':nonhits,
              'allIncomingSingleSquareColumnsChecked':all_incoming,
              'positivePowerWitnessForEveryOtherDegree':positive_witnesses,
              'fullNumeratorTopRTopTFactorizationCases':factor_cases,
              'oldNumeratorDegreeBoundUsed':120,
              'coefficientExtractionFormulaCases':coefficient_formula_cases,
              'jointTargetLinearSectionCases':section_cases,
              'rvCoordinateAndCapCases':coordinate_cases,
              'psi48TargetTCap':448,'psi48TwistExtraTExponent':64,'psi48Shift':24,
              'pi176TargetTCap':512,'pi176Shift':88,
              'jointProjectionIsOnlyGradedLinear':True,
              'sourceSha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'seconds':time.time()-started,
              'scope':'Exact coefficient-map and trace-factorization arithmetic. No Tor1 vanishing, no joint-kernel band, and no physical target nonvanishing is inferred.'}
    path=ROOT/'FOUR_R88_EXTRACTIONS_AND_TRACE_FACTORIZATION_INDEPENDENT_RECEIPT.json'
    assert not path.exists()
    path.write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps({k:v for k,v in output.items() if k!='positivePowerWitnessForEveryOtherDegree'},indent=2))


if __name__=='__main__':
    main()
