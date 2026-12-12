"""Exploratory mod-2 cobar calculation for CP^17/CP^8.

This computes whether the bottom h_3^2 representative is a cobar boundary.
The opposite Milnor coproduct is paired with the stated right CP-homology
coaction; a separate coassociativity check is included. No inference about
uncomputed Adams differentials is automated.
"""
from functools import lru_cache
from itertools import product
import json

W=(1,3,7,15)
Z=(0,0,0,0)

def degree(a): return sum(x*y for x,y in zip(a,W))
def plus(a,b): return tuple(x+y for x,y in zip(a,b))

@lru_cache(None)
def monomials(d):
    if d<0: return ()
    return tuple(a for a in product(*(range(d//w+1) for w in W))
                 if degree(a)==d)

def toggle(s,x):
    if x in s: s.remove(x)
    else: s.add(x)

def multiply_terms(A,B):
    out=set()
    for a,b in A:
        for c,d in B: toggle(out,(plus(a,c),plus(b,d)))
    return out

@lru_cache(None)
def coproduct(a):
    out={(Z,Z)}
    for n,power in enumerate(a,1):
        bit=0
        while power:
            if power&1:
                terms=set()
                for i in range(n+1):
                    left=list(Z); right=list(Z)
                    # Opposite of Delta xi_n = sum xi_(n-i)^(2^i) tensor xi_i.
                    if i: left[i-1]=1<<bit
                    if n-i: right[n-i-1]=1<<(i+bit)
                    terms.add((tuple(left),tuple(right)))
                out=multiply_terms(out,terms)
            power>>=1; bit+=1
    return frozenset(out)

@lru_cache(None)
def coaction(n,bottom):
    # Sq(R)x^k is read from (sum_i x^(2^i) xi_i^2)^k.
    # Each binary digit of k is assigned to exactly one summand.
    out=set()
    for k in range(bottom,n+1):
        bits=[1<<j for j in range(k.bit_length()) if k&(1<<j)]
        for choices in product(range(5),repeat=len(bits)):
            exponent=0; a=list(Z)
            for bit,i in zip(bits,choices):
                exponent+=bit*(1<<i)
                if i: a[i-1]+=2*bit
            if exponent==n: toggle(out,(k,tuple(a)))
    return frozenset(out)

def check_coassociative(bottom,top):
    for n in range(bottom,top+1):
        lhs=set(); rhs=set()
        for k,a in coaction(n,bottom):
            for j,b in coaction(k,bottom): toggle(lhs,(j,b,a))
            for b,c in coproduct(a): toggle(rhs,(k,b,c))
        if lhs!=rhs: raise AssertionError((n,lhs^rhs))

def differential1(n,a,bottom):
    out=set()
    for k,b in coaction(n,bottom):
        if b!=Z: toggle(out,(k,b,a))
    for b,c in coproduct(a):
        if b!=Z and c!=Z: toggle(out,(n,b,c))
    return out

def h3_square_boundary(bottom=9,top=17,total=16):
    check_coassociative(bottom,top)
    cols=[]
    for n in range(bottom,top+1):
        for a in monomials(total-2*(n-bottom)):
            if a!=Z: cols.append(((n,a),differential1(n,a,bottom)))
    rows=sorted(set().union(*(v for _,v in cols)))
    h3=(8,0,0,0); target=(bottom,h3,h3)
    if target not in rows: rows.append(target)
    ri={r:i for i,r in enumerate(rows)}
    pivots={}
    for col,(name,terms) in enumerate(cols):
        v=sum(1<<ri[r] for r in terms); witness=1<<col
        while v:
            p=v.bit_length()-1
            if p in pivots:
                w,z=pivots[p]; v^=w; witness^=z
            else:
                pivots[p]=(v,witness); break
    v=1<<ri[target]; witness=0
    while v:
        p=v.bit_length()-1
        if p not in pivots: break
        w,z=pivots[p]; v^=w; witness^=z
    report={"bottom":bottom,"top":top,"total_internal_degree":total,
            "C1_dimension":len(cols),"boundary_rank":len(pivots),
            "h3_square_is_boundary":v==0}
    if v==0:
        report["witness"]=[cols[i][0] for i in range(len(cols)) if witness>>i&1]
    else:
        # A linear functional on C2, vanishing on every C1 boundary and
        # taking value one on the target, is an independently checkable
        # certificate of non-boundary.
        free=v.bit_length()-1
        dual=1<<free
        for p in sorted(pivots):
            w,_=pivots[p]
            if ((w&dual).bit_count()&1): dual^=1<<p
        assert (dual>>ri[target])&1
        assert all(sum((dual>>ri[r])&1 for r in terms)%2==0
                   for _,terms in cols)
        report["dual_certificate"]=[rows[i] for i in range(len(rows)) if dual>>i&1]
    return report

if __name__=="__main__":
    print(json.dumps(h3_square_boundary(),indent=2))
