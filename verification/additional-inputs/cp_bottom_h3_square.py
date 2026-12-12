"""Exact F2 cobar boundary test for b_9 h_3^2 in CP^16/CP^8.

This is a finite research calculation, not an assertion about unresolved
Adams differentials.  It prints a linear functional certificate if the
displayed cycle is not a boundary.
"""
from functools import lru_cache
from itertools import product
import json

W = (1, 3, 7, 15)
ZERO = (0, 0, 0, 0)

def add(a, b):
    return tuple(x + y for x, y in zip(a, b))

def deg(a):
    return sum(x*y for x,y in zip(a,W))

@lru_cache(None)
def mons(n):
    if n < 0:
        return ()
    return tuple(a for a in product(*(range(n//w+1) for w in W)) if deg(a)==n)

def toggle(s, x):
    if x in s:
        s.remove(x)
    else:
        s.add(x)

def tensor_mul(a,b):
    out=set()
    for x,y in a:
        for u,v in b:
            toggle(out,(add(x,u),add(y,v)))
    return out

@lru_cache(None)
def coproduct(m):
    out={(ZERO,ZERO)}
    for n,power in enumerate(m,1):
        factor=set()
        for i in range(n+1):
            left=[0]*4
            right=[0]*4
            if n-i:
                left[n-i-1]=2**i
            if i:
                right[i-1]=1
            # Homology coaction is written on the right; this uses the
            # opposite Milnor coproduct to the usual left-comodule convention.
            factor.add((tuple(right),tuple(left)))
        for _ in range(power):
            out=tensor_mul(out,factor)
    return frozenset(out)

def poly_mul(a,b,cap):
    out=set()
    for i,m in a:
        for j,n in b:
            if i+j<=cap:
                toggle(out,(i+j,add(m,n)))
    return out

@lru_cache(None)
def coact(j):
    out={(j,ZERO)}
    # psi(b_j) coefficient of t^j in (t + xi1^2*t^2 + ...)^k.
    factor={(1,ZERO)}
    for i in range(1,5):
        v=[0]*4
        v[i-1]=2
        factor.add((2**i,tuple(v)))
    for k in range(9,j):
        p={(0,ZERO)}
        for _ in range(k):
            p=poly_mul(p,factor,j)
        for d,m in p:
            if d==j:
                out.add((k,m))
    return frozenset(out)

def differential(j, word):
    out=set()
    for k,a in coact(j):
        if a!=ZERO:
            toggle(out,(k,(a,)+word))
    for i,a in enumerate(word):
        for left,right in coproduct(a):
            if left!=ZERO and right!=ZERO:
                toggle(out,(j,word[:i]+(left,right)+word[i+1:]))
    return out

def basis(total,length):
    out=[]
    def words(n,s):
        if s==0:
            if n==0:
                yield ()
            return
        for d in range(1,n+1):
            for a in mons(d):
                for rest in words(n-d,s-1):
                    yield (a,)+rest
    for j in range(9,17):
        for w in words(total-2*j,length):
            out.append((j,w))
    return out

def main():
    b1=basis(34,1)
    b2=basis(34,2)
    index={x:i for i,x in enumerate(b2)}
    target=(9,((8,0,0,0),(8,0,0,0)))
    assert not differential(*target)
    columns=[]
    for x in b1:
        dx=differential(*x)
        dd=set()
        for y in dx:
            for z in differential(*y):
                toggle(dd,z)
        assert not dd,(x,dd)
        columns.append(sum(1<<index[y] for y in dx))
    # Row-reduce boundary columns while retaining target coefficient witnesses.
    pivots={}
    for col in columns:
        while col:
            p=col.bit_length()-1
            if p in pivots:
                col^=pivots[p]
            else:
                pivots[p]=col
                break
    residue=1<<index[target]
    while residue and residue.bit_length()-1 in pivots:
        residue^=pivots[residue.bit_length()-1]
    print(json.dumps({"C1_dimension":len(b1),"C2_dimension":len(b2),
        "boundary_rank":len(pivots),"is_boundary":residue==0},indent=2))
    if residue==0:
        return
    # Annihilator certificate from solving A^T lambda=0 with lambda(target)=1.
    equations=[(col,0) for col in columns]+[(1<<index[target],1)]
    rows={}
    for row,rhs in equations:
        while row:
            p=(row & -row).bit_length()-1
            if p in rows:
                r,s=rows[p];row^=r;rhs^=s
            else:
                rows[p]=(row,rhs);break
        assert row or rhs==0
    solution=0
    for p,(row,rhs) in sorted(rows.items(),reverse=True):
        if ((row & solution).bit_count() & 1)^rhs:
            solution|=1<<p
    assert all(((col & solution).bit_count()&1)==0 for col in columns)
    assert ((solution>>index[target])&1)==1
    support=[b2[i] for i in range(len(b2)) if (solution>>i)&1]
    print("Certificate support:")
    print(json.dumps(support,indent=2))

if __name__=="__main__":
    main()
