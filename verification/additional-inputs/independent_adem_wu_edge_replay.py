#!/usr/bin/env python3
"""Exact small algebra audit of the append600 top/edge, without a module solve.

Only Python's standard library is used. The complete normalizer and normalized
row formulas below retain coefficient-operation words without restricting them
to a primitive algebra. The full coefficient arrays for append600 are not formed.
"""
from math import comb
from functools import lru_cache
from pathlib import Path
import hashlib,json,time

ROOT=Path(__file__).resolve().parent
START=time.time()

def bit_binom(n,k):
    if k<0:return 0
    if n>=0:return 0 if k>n else comb(n,k)&1
    return comb(-n+k-1,k)&1

def flip(S,x):
    if x in S:S.remove(x)
    else:S.add(x)

def is_power(n):return n>0 and n&(n-1)==0

@lru_cache(None)
def Lambda(n,power):
    """Complete formal coefficient-operation words of the least-bit normalizer."""
    assert n>0 and is_power(power)
    if is_power(n):return frozenset([()]) if n==power else frozenset()
    low=n&-n;c=n-low
    out={(c,)} if power==low else set()
    for j in range(1,low//2+1):
        if bit_binom(c-j-1,low-2*j):
            for word in Lambda(n-j,power):flip(out,word+(j,))
    return frozenset(out)

def row_projection(u,v,power):
    """Formula (23), as complete words acting on a coefficient generator."""
    assert 0<u<2*v
    out={word+(v,) for word in Lambda(u,power)}
    for j in range(u//2+1):
        if bit_binom(v-j-1,u-2*j):
            for word in Lambda(u+v-j,power):
                flip(out,word+((j,) if j else ()))
    return frozenset(out)

def adem_product(a,b):
    if a>=2*b:return {(a,b)}
    return {(a+b-j,j) if j else (a+b,)
            for j in range(a//2+1) if bit_binom(b-j-1,a-2*j)}

def check_positive_adem_chain(u,v):
    bars={(u,v)}
    for j in range(1,u//2+1):
        if bit_binom(v-j-1,u-2*j):flip(bars,(u+v-j,j))
    assert all(a>0 and b>0 for a,b in bars)
    boundary=set()
    for a,b in bars:
        for word in adem_product(a,b):flip(boundary,(word,()))
        flip(boundary,((a,),(b,)))
    expected={((u,),(v,))}
    for j in range(u//2+1):
        if bit_binom(v-j-1,u-2*j):
            flip(expected,((u+v-j,),((j,) if j else ())))
    assert boundary==expected,(u,v)
    assert all(len(first)==1 for first,coefficient in boundary)
    return len(bars)

powers=[1,2,4,8,16,32,64,128,256,512]
normalizer_checks=0
leading_adem_checks=0
for n in range(1,723):
    low=n&-n
    if not is_power(n):
        assert bit_binom(n-low-1,low)==1
        leading_adem_checks+=1
    assert Lambda(n,low)==frozenset([() if n==low else (n-low,)])
    normalizer_checks+=1
    for power in powers:
        if power>low:
            assert not Lambda(n,power),(n,power)
            normalizer_checks+=1

pair_set={(2*r,512-r) for r in range(1,211)}
pair_set.add((256,256))
pair_set.update((2*a,256-a) for a in powers if a<=64)
positive_bars=sum(check_positive_adem_chain(u,v) for u,v in sorted(pair_set))
edge_rows=[]
for r in range(1,211):
    assert row_projection(2*r,512-r,512)==frozenset([(r,)])
    expected=frozenset([(384,)]) if r==128 else frozenset()
    assert row_projection(2*r,512-r,256)==expected
    edge_rows.append(dict(r=r,top512=[[r]],edge256=[[384]] if r==128 else []))
assert row_projection(256,256,256)==frozenset([(256,)])
assert not row_projection(256,256,512)
correction_rows=[dict(pair=[256,256],outer256=[[256]],outer512=[])]
for a in powers:
    if a>64:continue
    assert row_projection(2*a,256-a,256)==frozenset([(a,)])
    assert not row_projection(2*a,256-a,512)
    for larger in [512]:assert not row_projection(2*a,256-a,larger)
    correction_rows.append(dict(pair=[2*a,256-a],outer256=[[a]],outer512=[]))

def V(c,j):return bit_binom(c-j,j) if 0<=2*j<=c else 0
V1200=[j for j in range(601) if V(1200,j)]
assert all(not V(1200,j) for j in range(345,467))
assert all(V(1200,338-d)==V(1200,82-d) for d in range(122))
assert all(not V(1200,210-d) for d in range(34,122))
assert V(1200,177)==1
support210=[j for j in V1200 if 89<=j<=210]
assert support210==[177,178,180,184,192,193,194,196,200,209,210]
assert V(1200,81)==1 and V(1200,80)==0
assert V(1200,79)==0 and V(1200,77)==0

# Recover the complete enlarged-y factor, keeping the actual y^10 cap.
Y=set()
for j in range(5):
    if V(9,j):
        for k in (1,2,4,8):
            if j+k<10:flip(Y,j+k)
assert Y=={1,2,3,5}
source82=[(y,82-y) for y in Y if V(1200,82-y)]
assert source82==[(1,81)]
assert 5 in Y and V(36,18)==1 and V(192,8)==1
corrected_lowest_witness=[2,5,18,8,433,0]
assert sum(corrected_lowest_witness)==466

# Direct unscaled expansion of formula (25), with integer binomial coefficients.
linear_y=set()
for i in range(121):
    if not bit_binom(120,i):continue
    for j in range(385-i):
        if not bit_binom(600,j):continue
        k=384-i-j
        if not bit_binom(-1120,k):continue
        for a in range(j+1):
            if bit_binom(j,a):flip(linear_y,(81+k+a,i+j-a))
expected_linear={(465,0),(457,8),(425,40),(337,128)}
assert linear_y==expected_linear
assert all(1+v+t==466 and v<1201 and t<723 for v,t in linear_y)

# Independent 8th-power rescaling gives the same coefficient.
scaled=set()
for i in range(16):
    for j in range(12):
        if not(bit_binom(15,i) and bit_binom(11,j)):continue
        k=48-i-j
        if k<0 or not bit_binom(-12,k):continue
        for a in range(j+1):
            if bit_binom(j,a):flip(scaled,(81+8*(k+a),8*(i+j-a)))
assert scaled==linear_y

# Exact Euler-coordinate expansion, with the full auxiliary cap retained.
zeta_coeff=set()
for v,t in linear_y:
    for j in range(v+1):
        if bit_binom(v,j):flip(zeta_coeff,(j,t+v-j))
assert min(j for j,t in zeta_coeff)==32
assert (32,433) in zeta_coeff
assert all(1+j+t==466 and t<723 for j,t in zeta_coeff)

# Verify the compact factorization (27) without relying on root multiplicity.
factored=set()
for a in range(33):
    if not bit_binom(32,a):continue
    for v,t in ((96,0),(88,8),(64,32),(32,64),(0,96)):
        flip(factored,(337+a+v,32-a+t))
assert factored==linear_y

# Full Sq1 witness: Sq1 Sq384=Sq385 and only source y v81 remains.
sq1_y2_v465=0
for y,v in source82:
    dy=2-y;dv=465-v
    if dy>=0 and dv>=0 and dy+dv==385:
        sq1_y2_v465^=bit_binom(y-6,dy)*bit_binom(v-601,dv)
assert sq1_y2_v465==1
assert bit_binom(-520,384)==bit_binom(903,384)==1

# The associated linear-y quotient kills Sq1 y=y^2. Its local preimage is valid
# only after that extra quotient, not with the physical y^10 cap alone.
linear_preimage={(v-1,t) for v,t in linear_y}
linear_sq1=set()
for v,t in linear_preimage:
    if (v+1)&1:flip(linear_sq1,(v+1,t))
    if t&1:flip(linear_sq1,(v,t+1))
assert linear_sq1==linear_y

receipt=dict(
 schema='gp-independent-adem-wu-edge-and-frobenius-correction-v1',exact=True,
 coefficientModuleCaps=dict(x=6,y=10,z=37,w=193,v=1201,t=723),
 completeAdemPairsChecked=len(pair_set),positiveTwoBarsInThosePairs=positive_bars,
 nonpowerLeadingAdemChecks=leading_adem_checks,normalizerLeadingSupportChecks=normalizer_checks,
 top512RowsChecked=len(edge_rows),top512CancellationCoefficient='p210',
 remainingOuter256BeforeCorrection='Sq384 p82',
 wuPolynomial=dict(V1200Support=V1200,p466Zero=True,p338EqualsV256P82=True,p210AppendedSupport=support210,p210OldDegreeAtMost=33),
 originalEdgeLinearY=[[v,t] for v,t in sorted(linear_y)],
 originalEdgeNotDivisibleByV344=dict(witness=[1,337,128],columns=['y','v','t']),
 originalEdgeNotDivisibleByZeta344=dict(witness=[1,32,433],columns=['y','zeta','t']),
 fullSq1Witness=dict(coefficient=1,monomial=[2,465,0],columns=['y','v','t']),
 fullPairedWitness=dict(coefficient=1,monomial=[2,464,0],columns=['y','zeta','t']),
 associatedLinearYQuotient=dict(extraRelation='y^2=0',Sq1Preimage=[[v,t] for v,t in sorted(linear_preimage)]),
 correctionRows=correction_rows,
 coefficientIdentity='g+v^256 p210 = Sq256 p210 + sum_{a=1,2,4,8,16,32,64} Sq^a(U_a+v^256 V_a); U_a,V_a are the complete Lambda sums in equations16-17 of the proof.',
 remainingOuter256AfterCorrection='v^256 p210',outer512AfterCorrection=0,
 correctedEdgeDivisibleByV433=True,correctedEdgeOldCoefficientDegreeAtMost=33,
 correctedEdgeNonzeroWitness=dict(coefficient=1,monomial=corrected_lowest_witness,columns=['x','y','z','w','v','t']),
 lowerOuterCoordinates='All powers1 through128 retained by the complete terminating equation24. They have not been declared zero or evaluated by a full module solve.',
 fullAppend600BoundaryReplayPerformed=False,
 seconds=time.time()-START,sourceSHA256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
 proofSHA256=hashlib.sha256((ROOT/'INDEPENDENT_ADEM_WU_EDGE_AND_FROBENIUS_CORRECTION.md').read_bytes()).hexdigest(),
 scope='Independent full-Adem top/edge audit, exact full-cap coefficient witnesses, and a proved symbolic positive boundary correction. No Tor nonvanishing detector and no completed append600 primitive.')
(ROOT/'INDEPENDENT_ADEM_WU_EDGE_REPLAY_RECEIPT.json').write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps(receipt,indent=2))
