#!/usr/bin/env python3
"""Full admissible-bar replay of the top-corner detector coboundary.

After the exact w32 coefficient map the source has total half-degree3.
This checks every half and actual two-bar, not a selected relation family.
"""
from functools import lru_cache
from math import comb
from pathlib import Path
import hashlib,json

ROOT=Path(__file__).resolve().parent

def C(n,k):
    if k<0:return 0
    if n<0:return comb(k-n-1,k)&1
    return (comb(n,k)&1) if n>=k else 0

def toggle(S,e):
    if e in S:S.remove(e)
    else:S.add(e)

@lru_cache(None)
def normal(word):
    word=tuple(n for n in word if n)
    for i in range(len(word)-1):
        a,b=word[i:i+2]
        if a<2*b:
            out=set()
            for j in range(a//2+1):
                if C(b-j-1,a-2*j):
                    repl=(a+b-j,)+(j,)*(j>0)
                    out.symmetric_difference_update(normal(word[:i]+repl+word[i+2:]))
            return frozenset(out)
    return frozenset({word})

@lru_cache(None)
def compositions(n):
    if not n:return ((),)
    return tuple((a,)+w for a in range(1,n+1) for w in compositions(n-a))

def admissible(n):
    return tuple(w for w in compositions(n) if all(a>=2*b for a,b in zip(w,w[1:])))

def square_jet(n,mon,actual=False):
    if actual:
        if n&1:return set()
        n//=2
    y,r,v=mon;out=set()
    for dr in range(2-r):
        for dv in range(2-v):
            dy=n-dr-dv
            if dy>=0 and y+dy<10 and C(y-6,dy)*C(r+1,dr)*C(v+1,dv):
                out.add((y+dy,r+dr,v+dv))
    return out

def act_jet(word,poly,actual=False):
    out=set(poly)
    for n in reversed(word):
        nxt=set()
        for e in out:nxt.symmetric_difference_update(square_jet(n,e,actual))
        out=nxt
    return out

def act_y(word,d,actual=False):
    out={d}
    for n in reversed(word):
        if actual:
            if n&1:return set()
            n//=2
        out={e+n for e in out if e+n<10 and C(e-6,n)}
    return out

def beta(word,d,actual=False):
    return int((word==(2 if actual else 1,) and d==2)
               or (word==(6 if actual else 3,) and d==0))

def verify(actual):
    D=6 if actual else 3;records=[]
    for a in range(1,D):
        for b in range(1,D-a+1):
            rest=D-a-b
            if actual and rest&1:continue
            d=rest//2 if actual else rest
            for A in admissible(a):
                for B in admissible(b):
                    first={e for e in act_jet(B,{(d,0,0)},actual) if e[1]==1}
                    second=act_jet(A,first,actual)
                    theta=int((1,1,1) in second)
                    coboundary=0
                    for word in normal(A+B):coboundary^=beta(word,d,actual)
                    for e in act_y(B,d,actual):coboundary^=beta(A,e,actual)
                    assert theta==coboundary
                    records.append({'A':list(A),'B':list(B),'coefficientYDegree':d,
                                    'theta':theta,'deltaBeta':coboundary})
    return records

def main():
    wchecks=[]
    for n in range(1,33):
        value=C(-65-n,n)
        assert value==0
        wchecks.append([n,value])
    # Exact coefficient identities eta Sq1=ell, eta Sq2=mu, all others0.
    eta=[]
    for n in range(1,35):
        terms=[]
        for y in range(3):
            w=34-n-y
            if 0<=w<=32 and C(y-6,2-y)*C(w-97,32-w):terms.append([y,w])
        assert terms==([[1,32]] if n==1 else [[0,32]] if n==2 else [])
        eta.append({'operation':n,'sourceMonomialsYW':terms})
    half=verify(False);actual=verify(True)
    assert sum(r['theta'] for r in half)==sum(r['theta'] for r in actual)==1
    out={'schema':'gp-full-top-corner-detector-coboundary-v1','allChecksPassed':True,
         'w32IncomingBinomialChecks':wchecks,'etaPositiveActionChecks':eta,
         'halfTwoBars':half,'actualTwoBars':actual,
         'halfTwoBarCount':len(half),'actualTwoBarCount':len(actual),
         'halfCochainSupport':[{'operation':[1],'coefficientYDegree':2},
                               {'operation':[3],'coefficientYDegree':0}],
         'actualCochainSupport':[{'operation':[2],'coefficientYDegree':2},
                                 {'operation':[6],'coefficientYDegree':0}],
         'sourceSha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         'scope':'Complete half and actual admissible bar2 spaces after the exact jet/module-map reduction. The original yw32 target detector is a full actual coboundary on the top auxiliary source, so this entire source cannot hit f33. No obstruction to larger auxiliary rectangles or the full head is inferred.'}
    path=ROOT/'FULL_TOP_CORNER_OBSTRUCTION_RECEIPT.json'
    path.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k not in ('w32IncomingBinomialChecks','etaPositiveActionChecks','halfTwoBars','actualTwoBars')}),flush=True)

if __name__=='__main__':main()
