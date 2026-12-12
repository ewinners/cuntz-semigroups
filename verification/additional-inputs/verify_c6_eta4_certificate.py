"""Exact finite certificate: bottom h1*h4 is nonzero for CP17/CP7.
Standard library only. Conjugate Milnor generators, right CP coaction.
This script proves an E2 non-boundary only; permanence is in the proof note.
"""
from functools import lru_cache
from itertools import product
W=(1,3,7,15); Z=(0,0,0,0)
def deg(a): return sum(x*y for x,y in zip(a,W))
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def flip(S,x):
    if x in S:S.remove(x)
    else:S.add(x)
@lru_cache(None)
def monos(d):
    if d<0:return ()
    return tuple(a for a in product(*(range(d//w+1) for w in W)) if deg(a)==d)
@lru_cache(None)
def delta(a):
    out={(Z,Z)}
    for n,p in enumerate(a,1):
        bit=0
        while p:
            if p&1:
                terms=set()
                for i in range(n+1):
                    l=list(Z);r=list(Z)
                    if i:l[i-1]=1<<bit
                    if n-i:r[n-i-1]=1<<(i+bit)
                    terms.add((tuple(l),tuple(r)))
                nxt=set()
                for l,r in out:
                    for ll,rr in terms:flip(nxt,(add(l,ll),add(r,rr)))
                out=nxt
            p>>=1;bit+=1
    return frozenset(out)
@lru_cache(None)
def psi(n):
    out=set()
    for k in range(8,n+1):
        bits=[1<<j for j in range(k.bit_length()) if k>>j&1]
        for choices in product(range(5),repeat=len(bits)):
            exponent=0;a=list(Z)
            for bit,i in zip(bits,choices):
                exponent+=bit*(1<<i)
                if i:a[i-1]+=2*bit
            if exponent==n:flip(out,(k,tuple(a)))
    return frozenset(out)
def d1(n,a):
    out=set()
    for k,b in psi(n):
        if b!=Z:flip(out,(k,b,a))
    for b,c in delta(a):
        if b!=Z and c!=Z:flip(out,(n,b,c))
    return out
C={(8,(2,0,0,0),(16,0,0,0)),(8,(14,0,0,0),(4,0,0,0)),
   (8,(15,0,0,0),(3,0,0,0)),(8,(16,0,0,0),(2,0,0,0)),
   (15,(1,0,0,0),(3,0,0,0)),(15,(2,0,0,0),(2,0,0,0))}
for n in range(8,18):
    l=set();r=set()
    for k,a in psi(n):
        for j,b in psi(k):flip(l,(j,b,a))
        for b,c in delta(a):flip(r,(k,b,c))
    assert l==r,('coassociativity',n)
count=0
for n in range(8,18):
    for a in monos(18-2*(n-8)):
        if a==Z:continue
        count+=1
        assert len(d1(n,a)&C)%2==0,('certificate fails',n,a)
assert count==59
h1=(2,0,0,0);h4=(16,0,0,0)
assert psi(8)==frozenset({(8,Z)})
assert delta(h1)==frozenset({(h1,Z),(Z,h1)})
assert delta(h4)==frozenset({(h4,Z),(Z,h4)})
assert (8,h1,h4) in C
print('PASS: coaction coassociative; 59 C1 boundaries annihilated; target is a cycle and pairs to one.')
