#!/usr/bin/env python3
"""Exact sparse-polynomial interface for the two-cutoff gluing problem.

Coefficients are F2 sets of tuples (x,y,z,w,r,t), unless a function explicitly
says vt. The complete ordinary-bar differential is an injected callback:
    differential(module_name, chain) -> chain.
The callback must preserve all multiplication faces and use the specified
module action. This file supplies coefficient maps, not a new Tor solver.
A chain maps its immutable tuple of bar-slot labels to a coefficient set;
zero-chains have key (). Slot labels are passed through without alteration.

The command-line verification does NOT claim to have supplied the literal
primary, its head primitive, or its corrected append88 primitive.
"""
from __future__ import annotations
from collections.abc import Callable
from functools import lru_cache
from hashlib import sha256
from math import comb
from pathlib import Path
import json

ROOT = Path(__file__).parent
OLD_CAPS = (6, 10, 37, 193)
EMPTY = frozenset()
Poly = frozenset[tuple[int, int, int, int, int, int]]
Chain = dict[tuple, Poly]
Differential = Callable[[str, Chain], Chain]


@lru_cache(None)
def submasks(n: int) -> tuple[int, ...]:
    assert n >= 0
    out = []
    k = n
    while True:
        out.append(k)
        if k == 0:
            return tuple(out)
        k = (k-1) & n


def binom(n: int, k: int) -> int:
    if k < 0:
        return 0
    if n < 0:
        return comb(-n+k-1, k) & 1
    return (comb(n, k) & 1) if k <= n else 0


def poly(*terms: tuple[int, ...]) -> Poly:
    out = set()
    for term in terms:
        assert len(term) == 6 and all(i >= 0 for i in term)
        if all(term[i] < OLD_CAPS[i] for i in range(4)):
            out.symmetric_difference_update({tuple(term)})
    return frozenset(out)


def add(*ps: Poly) -> Poly:
    out = set()
    for p in ps:
        out.symmetric_difference_update(p)
    return frozenset(out)


def shift(p: Poly, r: int = 0, t: int = 0) -> Poly:
    assert r >= 0 and t >= 0
    return frozenset(q[:4] + (q[4]+r, q[5]+t) for q in p)


def reduce_rt(p: Poly, rcap: int | None = None,
              tcap: int | None = None) -> Poly:
    return frozenset(q for q in p
                     if all(q[i] < OLD_CAPS[i] for i in range(4))
                     and (rcap is None or q[4] < rcap)
                     and (tcap is None or q[5] < tcap))


def change_first_variable(p: Poly) -> Poly:
    """The involution r=v+t, or its inverse v=r+t; no new cap is applied."""
    out = set()
    for q in p:
        for a in submasks(q[4]):
            out.symmetric_difference_update({q[:4] + (a, q[5]+q[4]-a)})
    return frozenset(out)


rt_to_vt = change_first_variable
vt_to_rt = change_first_variable


def reduce_Q(p: Poly) -> Poly:
    return reduce_rt(p, 600, 723)


def reduce_R88(p: Poly) -> Poly:
    return reduce_rt(p, 88, 723)


def reduce_G(p: Poly) -> Poly:
    # In G, v1024=t723=0 implies r1024=0, and conversely.
    return reduce_rt(p, 1024, 723)


def project_H(p: Poly) -> Poly:
    vt = rt_to_vt(reduce_Q(p))
    vt = frozenset(q for q in vt if q[4] < 177 and q[5] < 512)
    return vt_to_rt(vt)


def multiply_mu(p: Poly, target: str = 'none') -> Poly:
    out = add(*(shift(p, j, 177-j) for j in submasks(177)))
    if target == 'Q':
        return reduce_Q(out)
    if target == 'R88':
        return reduce_R88(out)
    if target == 'G':
        return reduce_G(out)
    assert target == 'none'
    return out


def multiply_lambda(p: Poly, target: str = 'Q') -> Poly:
    out = shift(p, 512)
    if target == 'Q':
        return reduce_Q(out)
    if target == 'G':
        return reduce_G(out)
    assert target == 'none'
    return out


def split_Q(p: Poly) -> tuple[Poly, Poly, Poly]:
    """Return head,b,a with p=head+lambda*b+mu*a in Q.

    Crucial order: a uses the UNREDUCED vt polynomial b0. Reducing b before
    using it in a may erase an Euler lift and its old-residue correction.
    The returned b alone is subsequently reduced modulo r88.
    """
    q = reduce_Q(p)
    qvt = rt_to_vt(q)
    headvt = frozenset(x for x in qvt if x[4] < 177 and x[5] < 512)
    a0vt = frozenset(x[:4] + (x[4]-177, x[5])
                     for x in qvt if x[4] >= 177)
    b0vt = frozenset(x[:4] + (x[4], x[5]-512)
                     for x in qvt if x[4] < 177 and x[5] >= 512)
    avt = add(a0vt, shift(b0vt, 335))
    a = reduce_G(vt_to_rt(avt))
    b = reduce_R88(vt_to_rt(b0vt))
    head = vt_to_rt(headvt)
    assert add(head, multiply_lambda(b), multiply_mu(a, 'Q')) == q
    assert head == project_H(q)
    return head, b, a


def divide_mu_in_R88(p: Poly) -> tuple[Poly, Poly]:
    """Monic t division by (r+t)^177 mod r88, before t723 can intervene.

    For the intended uses every input coefficient has degree <=210. The
    return is quotient,remainder with r<88 and remainder t<177.
    """
    p = reduce_R88(p)
    assert all(sum(q) <= 210 for q in p), 'outside the certified low band'
    remainder = set(p)
    quotient = set()
    while remainder:
        top = max(remainder, key=lambda q: (q[5], q[:5]))
        if top[5] < 177:
            break
        term = top[:4] + (top[4], top[5]-177)
        quotient.symmetric_difference_update({term})
        remainder.symmetric_difference_update(multiply_mu(frozenset({term}), 'R88'))
    quotient = frozenset(quotient)
    remainder = frozenset(remainder)
    assert add(multiply_mu(quotient, 'R88'), remainder) == p
    assert all(q[5] < 177 for q in remainder)
    return quotient, remainder


def project_Q88_low(p: Poly) -> Poly:
    """Canonical physical-Q88 representative, only in degrees <=210."""
    return divide_mu_in_R88(p)[1]


def divide_lambda_in_G(p: Poly) -> Poly:
    p = reduce_G(p)
    assert all(q[4] >= 512 for q in p), 'not divisible by lambda in G'
    return frozenset(q[:4] + (q[4]-512, q[5]) for q in p)


def extract_curvature(db: Poly, da: Poly, degree: int = 33) -> Poly:
    gamma, remainder = divide_mu_in_R88(db)
    assert not remainder, 'the first curvature division has a remainder'
    other = divide_lambda_in_G(da)
    assert gamma == other, 'the two exact intersection divisions disagree'
    assert all(sum(q) == degree for q in gamma), 'wrong curvature degree'
    return gamma


def residue_G(a: Poly) -> Poly:
    """Exact old residue, retaining t and old variables; r becomes zero."""
    return frozenset(q[:4] + (0, q[5]) for q in a if q[4] == 423)


def psi_J(p: Poly) -> Poly:
    head, b, a = split_Q(p)
    assert not head, 'psi is defined on J, not all Q'
    return residue_G(a)


def old_f33_detector(p: Poly) -> int:
    return int((0, 1, 0, 32, 0, 0) in p)


def map_chain(c: Chain, f: Callable[[Poly], Poly]) -> Chain:
    out = {}
    for slots, coefficient in c.items():
        value = f(coefficient)
        if value:
            out[slots] = value
    return out


def add_chains(*cs: Chain) -> Chain:
    out = {}
    for c in cs:
        for slots, coefficient in c.items():
            value = add(out.get(slots, EMPTY), coefficient)
            if value:
                out[slots] = value
            else:
                out.pop(slots, None)
    return out


def zero_chain_value(c: Chain) -> Poly:
    assert set(c).issubset({()}), 'expected a complete zero-chain'
    return c.get((), EMPTY)


def split_chain(c: Chain) -> tuple[Chain, Chain, Chain]:
    head, b, a = {}, {}, {}
    for slots, coefficient in c.items():
        values = split_Q(coefficient)
        for destination, value in zip((head, b, a), values):
            if value:
                destination[slots] = value
    return head, b, a


def reduce_primary_to_gluing(z: Chain, head_primitive: Chain,
                              differential: Differential) -> dict:
    """Use a SUPPLIED complete head primitive; do not invent its existence."""
    assert not differential('Q', z), 'the supplied primary is not closed'
    head = map_chain(z, project_H)
    assert differential('H', head_primitive) == head, 'head primitive failed'
    head_lift = map_chain(head_primitive, project_H)
    residual = add_chains(z, differential('Q', head_lift))
    h, b, a = split_chain(residual)
    assert not h, 'head residual is nonzero'
    gamma = extract_curvature(
        zero_chain_value(differential('R88', b)),
        zero_chain_value(differential('G', a)))
    q = map_chain(b, project_Q88_low)
    assert not differential('Q88', q), 'corrected append88 cycle failed'
    old_residue = map_chain(a, residue_G)
    assert not differential('old', old_residue), 'old residue is not a cycle'
    return {'head_lift': head_lift, 'residual': residual, 'b': b, 'a': a,
            'q88': q, 'gamma33': gamma, 'old_residue_chain': old_residue,
            'degree33_detector': old_f33_detector(gamma)}


def head_secondary_curvature(y: Chain, differential: Differential) -> dict:
    """Compute Theta on a SUPPLIED complete head two-cycle."""
    assert not differential('H', y), 'head input is not a full two-cycle'
    lift = map_chain(y, project_H)
    residual = differential('Q', lift)
    h, b, a = split_chain(residual)
    assert not h
    gamma = extract_curvature(
        zero_chain_value(differential('R88', b)),
        zero_chain_value(differential('G', a)))
    return {'gamma33': gamma, 'old_residue_chain': map_chain(a, residue_G),
            'q88': map_chain(b, project_Q88_low)}


def close_projective_cycle(data: dict, q88_primitive: Chain,
                           differential: Differential) -> dict:
    """A SUPPLIED actual-Q88 primitive determines the exact intersection h."""
    assert differential('Q88', q88_primitive) == data['q88']
    lifted = map_chain(q88_primitive, project_Q88_low)
    mu_h = add_chains(data['b'], differential('R88', lifted))
    h = {}
    for slots, coefficient in mu_h.items():
        value, remainder = divide_mu_in_R88(coefficient)
        assert not remainder, 'the lifted primitive does not divide by mu'
        if value:
            h[slots] = value
    assert zero_chain_value(differential('F', h)) == data['gamma33']
    closed_a = add_chains(data['a'],
                          map_chain(h, lambda p: multiply_lambda(p, 'G')))
    assert not differential('G', closed_a)
    assert map_chain(closed_a, residue_G) == data['old_residue_chain']
    partial_primitive = add_chains(
        data['head_lift'], map_chain(lifted, multiply_lambda))
    return {'h': h, 'closed_projective_source': closed_a,
            'partial_primitive': partial_primitive,
            'old_residue_chain': data['old_residue_chain']}


def finish_primary(z: Chain, data: dict, g_primitive: Chain,
                   differential: Differential) -> Chain:
    assert differential('G', g_primitive) == data['closed_projective_source']
    full = add_chains(data['partial_primitive'],
                      map_chain(g_primitive, lambda p: multiply_mu(p, 'Q')))
    assert differential('Q', full) == z
    return full


def check_callback_pipeline():
    """A zero fixture checks conventions only, not a missing mathematical gate."""
    def d(module, chain):
        assert not chain
        return {}
    first = reduce_primary_to_gluing({}, {}, d)
    assert first['gamma33'] == EMPTY and not first['old_residue_chain']
    assert not head_secondary_curvature({}, d)['gamma33']
    second = close_projective_cycle(first, {}, d)
    assert not finish_primary({}, second, {}, d)


def main():
    counts = {'criticalScalarQSplittings': 0, 'allScalarGammaDegreesThrough33': 0,
              'criticalScalarGammaDivisions': 0, 'criticalProjectiveResidues': 0,
              'criticalEulerIdealResidues': 0}
    # Exhaustive scalar basis at the primary coefficient degree. Old tags do
    # not enter these two cutoff divisions; their caps are checked separately.
    for j in range(600):
        p = poly((0, 0, 0, 0, j, 722-j))
        split_Q(p)
        counts['criticalScalarQSplittings'] += 1
    for degree in range(34):
        for j in range(degree+1):
            gamma = poly((0, 0, 0, 0, j, degree-j))
            db = multiply_mu(gamma, 'R88')
            da = multiply_lambda(gamma, 'G')
            assert extract_curvature(db, da, degree) == gamma
            assert not project_Q88_low(db)
            counts['allScalarGammaDegreesThrough33'] += 1
            if degree == 33:
                counts['criticalScalarGammaDivisions'] += 1
    for j in range(546):
        a = poly((0, 0, 0, 0, j, 545-j))
        q = multiply_mu(a, 'Q')
        assert psi_J(q) == residue_G(a)
        counts['criticalProjectiveResidues'] += 1
    for j in range(88):
        b = poly((0, 0, 0, 0, j, 210-j))
        assert not psi_J(multiply_lambda(b))
        counts['criticalEulerIdealResidues'] += 1
    assert submasks(177) == (177, 176, 161, 160, 145, 144, 129, 128,
                            49, 48, 33, 32, 17, 16, 1, 0)
    mu_r88 = reduce_R88(multiply_mu(poly((0, 0, 0, 0, 0, 0))))
    assert sorted(q[4] for q in mu_r88) == [0, 1, 16, 17, 32, 33, 48, 49]
    # Every t coefficient in this critical band agrees under the512 shift.
    shift_checks = 0
    for j in range(211):
        for n in range(211-j):
            assert binom(j+120+512, n) == binom(j+120, n)
            shift_checks += 1
    # Exact Laurent-residue A-linearity, including the endpoint j=0.
    for n in range(1, 424):
        assert binom(1023-n, n) == binom(-1-n, n) == binom(2*n, n) == 0
    # A low-v high-t term contributes a nonzero old residue: omitting the
    # v335*b0 term in the division would change this answer from1 to0.
    low_v_high_t = vt_to_rt(poly((0, 0, 0, 0, 88, 512)))
    assert psi_J(low_v_high_t) == poly((0, 0, 0, 0, 0, 0))
    for j in range(177):
        assert binom(j+335, 423) == binom(88, j-88)
    # Full old-tag witness from the retained literal f33 source.
    provenance = ROOT.parent/'append600_audit/B433_INDEPENDENT_FULL_HIT_OBSTRUCTION.json'
    prior = json.loads(provenance.read_text())
    prior_verifier = ROOT.parent/'append600_audit/independent_b433_hit_obstruction.py'
    assert prior['verifierSha256'] == sha256(prior_verifier.read_bytes()).hexdigest()
    f33_vt = poly(*(tuple(q[:4]) + (q[4], 0) for q in prior['fullSymbol']))
    f33 = vt_to_rt(f33_vt)
    assert old_f33_detector(f33) == 1
    assert extract_curvature(multiply_mu(f33, 'R88'),
                             multiply_lambda(f33, 'G')) == f33
    witness = poly((2, 5, 18, 8, 0, 0))
    assert len(witness) == 1
    assert extract_curvature(multiply_mu(witness, 'R88'),
                             multiply_lambda(witness, 'G')) == witness
    assert not poly((6, 0, 0, 0, 0, 0))
    assert not poly((0, 10, 0, 0, 0, 0))
    assert not poly((0, 0, 37, 0, 0, 0))
    assert not poly((0, 0, 0, 193, 0, 0))
    check_callback_pipeline()
    proof = ROOT/'EXACT_F33_GLUING_AND_COMMON_HEAD_SECONDARY_GATE.md'
    receipt = {
        'schema': 'gp-f33-cutoff-gluing-interface-v1', 'passed': True,
        'allChecksExactOverF2': True, 'parameters': {
            'primaryInternalDegree': 722, 'lambdaShift': 512, 'muShift': 177,
            'intersectionShift': 689, 'intersectionSourceDegree': 33,
            'correctedPhysicalAppend88Degree': 210,
            'projectiveSourceDegree': 545, 'laurentDegree': 121,
            'laurentPoleBound': 424, 'oldResidueDegree': 122},
        'coefficientChecks': counts, 't512ShiftBinomialChecks': shift_checks,
        'residueCentralBinomialChecks': 423,
        'lowVHighTResidueWitness': {'coefficient': 'v88 t512',
                                  'psiValue': '1', 'retainsUnreducedB0': True},
        'muModuloR88Support': sorted(q[4] for q in mu_r88),
        'literalF33FixtureTermsInVT': len(f33_vt),
        'literalF33FixtureTermsInRT': len(f33),
        'literalF33FixtureDetector': old_f33_detector(f33),
        'f33IsOnlyInterfaceFixtureNotActualCurvature': True,
        'priorDetectorProvenanceSha256': sha256(provenance.read_bytes()).hexdigest(),
        'priorDetectorVerifierSha256': sha256(prior_verifier.read_bytes()).hexdigest(),
        'reusableFunctions': ['split_Q', 'extract_curvature', 'psi_J',
            'reduce_primary_to_gluing', 'head_secondary_curvature',
            'close_projective_cycle', 'finish_primary'],
        'completeOrdinaryBarDifferentialRequiredFromCaller': True,
        'missingInputsNotManufactured': ['literal primary head primitive',
            'corrected physical append88 primitive',
            'closed projective-source finite-window primitive'],
        'scope': 'Exact coefficient maps and proved ordinary-bar gluing interface; no literal primary vanishing is asserted.',
        'proofSha256': sha256(proof.read_bytes()).hexdigest(),
        'verifierSha256': sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    (ROOT/'F33_CUTOFF_GLUING_RECEIPT.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps(receipt, indent=2))


if __name__ == '__main__':
    main()
