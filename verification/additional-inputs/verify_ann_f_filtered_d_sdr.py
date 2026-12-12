#!/usr/bin/env python3
"""Literal first-square SDR and initial coefficient change, original polynomials."""
from pathlib import Path
from math import comb
import hashlib,json,time

HERE=Path(__file__).resolve().parent
FRONT=HERE.parents[1]/'e1_transport'
ZERO=(0,0,0,0,0,0)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def flip(p,m):
    if m in p:p.remove(m)
    else:p.add(m)
def allowed(m):return m[0]<6 and m[1]<9 and m[2]<37 and m[5]<177
def mono(i,n):
    m=list(ZERO);m[i]=n;return {tuple(m)}
def mul(p,q):
    out=set()
    for a in p:
        for b in q:
            m=tuple(x+y for x,y in zip(a,b))
            if allowed(m):flip(out,m)
    return out
def linear_power(i,j,n):
    out=set()
    for k in range(n+1):
        if comb(n,k)%2:
            m=list(ZERO);m[i]=k;m[j]=n-k
            if allowed(m):flip(out,tuple(m))
    return out
def ordinary_d(p):
    out=set()
    for m in p:
        for i,n in enumerate(m):
            if n%2:
                a=list(m);a[i]+=1;a=tuple(a)
                if allowed(a):flip(out,a)
    return out
def twisted_d(p):return ordinary_d(p)^mul(mono(5,1),p)

F={ZERO};Fdiv={ZERO}
for i,n in enumerate((2,4,18,96)):
    F=mul(F,linear_power(i,4,n))
    Fdiv=mul(Fdiv,linear_power(i,4,n-(i==0)))
Ftop=mono(4,120)
assert Ftop <= F
Frest=F^Ftop
Fold={(2,4,18,96,0,0)}
h={(1,4,18,96,0,0)}
J={tuple(list(m[:4])+[m[4]-1,m[5]]) for m in F^Fold} ^ h

def reduce_f(p):
    p=set(p)
    while any(m[4]>=120 for m in p):
        m=max((m for m in p if m[4]>=120),key=lambda m:m[4])
        p.remove(m);a=list(m);a[4]-=120
        p^=mul({tuple(a)},Frest)
    return p
def D(p):return reduce_f(twisted_d(p))
def p_t(p):
    assert all(m[4]<120 for m in p)
    c0={m for m in p if m[4]==0}
    c119={tuple(list(m[:4])+[0,m[5]]) for m in p if m[4]==119}
    return c0^mul(c119,h),c119
def i_t(pair):return pair[0]^mul(pair[1],J)
def h_t(p):
    return {tuple(list(m[:4])+[m[4]-1,m[5]]) for m in p if 2<=m[4]<=118 and m[4]%2==0}
def p_v(p):return {tuple(list(m[:5])+[0]) for m in p if m[5]==176}
def i_v(p):return mul(p,mono(5,176))
def h_v(p):return {tuple(list(m[:5])+[m[5]-1]) for m in p if m[5]%2}

def main():
    start=time.time()
    assert ordinary_d(F)==set() and ordinary_d(h)==Fold
    assert ordinary_d(J)==F
    assert reduce_f(ordinary_d(J))==set()
    t_checks=0
    for j in range(120):
        m=mono(4,j)
        assert D(h_t(m))^h_t(D(m))==m^i_t(p_t(m))
        assert h_t(h_t(m))==set()
        assert p_t(h_t(m))==(set(),set())
        t_checks+=1
    for u in (mono(0,1),mono(1,8),mono(2,36),mono(3,159),mono(5,175)):
        for pair in ((u,set()),(set(),u)):
            assert p_t(i_t(pair))==pair
            assert h_t(i_t(pair))==set()
    v_checks=0
    for k in range(177):
        m=mono(5,k)
        assert twisted_d(h_v(m))^h_v(twisted_d(m))==m^i_v(p_v(m))
        assert h_v(h_v(m))==set()
        v_checks+=1
    H={(k,0,0,0,0,176-k) for k in range(6)}
    g={(1,0,0,0,0,174),(3,0,0,0,0,172),(5,0,0,0,0,170)}
    qF=mul(Fdiv,H)
    accepted=FRONT/'ANN_F_LOW_OLD_SOURCE_IDENTITIES_RECEIPT.json'
    old=json.loads(accepted.read_text())
    assert sorted(qF)==sorted(map(tuple,old['qFMonomialsXYZWTV']))
    assert twisted_d(g)==H^mono(5,176)
    assert twisted_d(H)==set()
    assert D(qF)==set()
    assert p_t(qF)==(set(),H)
    correction=h_t(qF)^mul(J,g)
    difference=qF^mul(J,mono(5,176))
    assert D(correction)==difference
    assert all(sum(m)==294 and 1<=sum(m[:4])<160 for m in correction)
    assert all(sum(m[:4])<160 for m in qF|difference|twisted_d(correction))
    # All old coefficients here lie strictly below the nonmonomial G160 relation.
    # That relation is covered by the structural monic proof, not sampled as a cap.
    receipt={'schema':'gp-ann-F-filtered-D-SDR-and-initial-change-v1','allChecksPassed':True,
      'sourceSha256':sha(__file__),'antecedentSourceIdentityReceiptSha256':sha(accepted),
      'originalMonicSourceProofSha256':sha(FRONT/'F_NUMERATOR_ANNIHILATOR_SOURCE_REDUCTION.md'),
      'FMonomials':len(F),'JMonomials':len(J),'allTModuleBasisSDRChecks':t_checks,
      'allVTwistBasisSDRChecks':v_checks,'qFMonomials':len(qF),
      'correctionMonomials':len(correction),'correctionOldSupport':[min(sum(m[:4]) for m in correction),max(sum(m[:4]) for m in correction)],
      'literalCorrectionXYZWTV':[list(m) for m in sorted(correction)],
      'literalJXYZWTV':[list(m) for m in sorted(J)],
      'literalQFPlusJv176XYZWTV':[list(m) for m in sorted(difference)],
      'exactInitialIdentity':'q_F + J*v^176 = D(h_t(q_F)+J*g)',
      'filteredDComplexTarget':'(C_qa,D_C) tensor span{1,J119} tensor v176',
      'scope':'Exact filtered first-half-square complex reduction and actual A11 change of representative. It is not a full Steenrod-module equivalence, Tor equivalence, or actual primitive for the initial one-cycle.',
      'seconds':time.time()-start}
    out=HERE/'ANN_F_FILTERED_D_SDR_AND_INITIAL_CHANGE_RECEIPT.json'
    assert not out.exists();out.write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps({k:v for k,v in receipt.items() if not k.endswith('XYZWTV')},indent=2))

if __name__=='__main__':main()
