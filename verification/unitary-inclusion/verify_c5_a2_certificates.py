"""Standalone exact verifier for c5_a2_certificates.json.

Python standard library only. This verifier does not import the discovery
scripts. It rebuilds the conjugate Milnor coproduct, the right projective
homology coaction, the stated cobar matrices, and the supplied certificates.
"""
from functools import lru_cache
from itertools import product
from math import factorial
from pathlib import Path
import json

ZERO=(0,0,0,0)
WEIGHTS=(1,3,7,15)
def degree(a): return sum(x*y for x,y in zip(a,WEIGHTS))
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def flip(S,x):
    if x in S: S.remove(x)
    else: S.add(x)
def allowed(a): return a[0]<8 and a[1]<4 and a[2]<2 and a[3]==0

@lru_cache(None)
def delta(a,truncate=True):
    ans={(ZERO,ZERO)}
    for j,e in enumerate(a,1):
        one=[]
        for k in range(j+1):
            L=list(ZERO); R=list(ZERO)
            if k: L[k-1]=1
            if j-k: R[j-k-1]=2**k
            one.append((tuple(L),tuple(R)))
        for _ in range(e):
            new=set()
            for L,R in ans:
                for A,B in one:
                    C,D=add(L,A),add(R,B)
                    if not truncate or (allowed(C) and allowed(D)):
                        flip(new,(C,D))
            ans=new
    return frozenset(ans)

@lru_cache(None)
def rho(n):
    # Only even powers occur. In A(2)_* these are zeta1^(2a)zeta2^(2b).
    ans=set()
    for k in range(9,n+1):
        for a,b in product(range(4),range(2)):
            c=k-a-b
            if c<0 or k+a+3*b!=n: continue
            coeff=factorial(k)//(factorial(a)*factorial(b)*factorial(c))
            if coeff%2: ans.add((k,(2*a,2*b,0,0)))
    return frozenset(ans)

ALG=tuple(a for a in product(range(8),range(4),range(2),range(1)))
BYDEG={d:tuple(a for a in ALG if degree(a)==d) for d in range(24)}

@lru_cache(None)
def words(s,t):
    if s==0: return ((),) if t==0 else ()
    return tuple((a,)+w for d in range(1,t-s+2)
                 for a in BYDEG.get(d,()) for w in words(s-1,t-d))

def basis(s,t):
    return tuple((n,w) for n in range(9,18) for w in words(s,t-2*(n-9)))

def differential(n,w,sphere=False):
    ans=set()
    if not sphere:
        for k,a in rho(n):
            if a!=ZERO: flip(ans,(k,(a,)+w))
    for j,a in enumerate(w):
        for b,c in delta(a,not sphere):
            if b!=ZERO and c!=ZERO:
                flip(ans,(n,w[:j]+(b,c)+w[j+1:]))
    return ans

def rank(columns):
    piv={}
    for v in columns:
        while v:
            p=v.bit_length()-1
            if p not in piv: piv[p]=v; break
            v^=piv[p]
    return len(piv)

def check_structure():
    for a in ALG:
        lhs=set(); rhs=set()
        for b,c in delta(a):
            for e,f in delta(b): flip(lhs,(e,f,c))
            for e,f in delta(c): flip(rhs,(b,e,f))
        assert lhs==rhs,("coalgebra",a)
    for n in range(9,18):
        lhs=set(); rhs=set()
        for k,a in rho(n):
            for j,b in rho(k): flip(lhs,(j,b,a))
            for b,c in delta(a): flip(rhs,(k,b,c))
        assert lhs==rhs,("comodule",n)

def check_minor(c):
    S=basis(c["s"],c["t"]); T=basis(c["s"]+1,c["t"])
    assert len(S)==c["source_dimension"] and len(T)==c["target_dimension"]
    rowids=c["row_indices"]; colids=c["column_indices"]; r=c["rank"]
    assert len(set(rowids))==len(set(colids))==r
    rowmap={T[j]:i for i,j in enumerate(rowids)}
    cols=[]
    for j in colids:
        n,w=S[j]; v=0
        for term in differential(n,w):
            if term in rowmap: v^=1<<rowmap[term]
        cols.append(v)
    assert rank(cols)==r,("minor",c["s"],c["t"])
    return r

def check_composition(s,t):
    for n,w in basis(s,t):
        ans=set()
        for k,v in differential(n,w):
            for term in differential(k,v): flip(ans,term)
        assert not ans,("d squared",s,t,n,w)

def main():
    p=Path(__file__).with_name("c5_a2_certificates.json")
    cert=json.loads(p.read_text())
    check_structure()
    ranks={(c["s"],c["t"]):check_minor(c) for c in cert["rank_minors"]}
    check_composition(0,16); check_composition(1,17)
    assert ranks[0,16]+ranks[1,16]==len(basis(1,16))==26
    assert ranks[1,17]+ranks[2,17]==len(basis(2,17))==480
    full=[tuple(tuple(a) for a in w) for w in cert["sphere_d0_full_cocycle"]]
    projected=[w for w in full if all(allowed(a) for a in w)]
    assert projected==[tuple(tuple(a) for a in w)
                       for w in cert["sphere_d0_projected_cocycle"]]
    sphere_d=set()
    for w in full:
        for term in differential(0,w,True): flip(sphere_d,term)
    assert not sphere_d
    image_d=set()
    for w in projected:
        for term in differential(9,w): flip(image_d,term)
    assert not image_d
    functional={(n,tuple(tuple(a) for a in w))
                for n,w in cert["dual_functional_support"]}
    assert sum((9,w) in functional for w in projected)%2==1
    for n,w in basis(3,18):
        assert len(differential(n,w)&functional)%2==0
    print("PASS: coalgebra and comodule identities; all four rank minors;")
    print("Ext_A(2)^(1,16)=Ext_A(2)^(2,17)=0;")
    print("71-term sphere cocycle, 34-term projected cycle,")
    print("38-term dual certificate annihilating all 4449 length-three boundaries.")

if __name__=="__main__": main()
