"""Verify a rank test with integer signed-binomial substitutions and denominator clearing.

Independent of the lattice membership solver. Polynomial arrays use target coordinates
H_x-1, H-1, T-1. Integer overflow at bit 64 is harmless for the supported 2-adic precision.
"""
import json
import math
import sys
from functools import cache
from pathlib import Path

import numpy as np


@cache
def choose(a,b):
    if b<0:
        return 0
    if a>=0:
        return math.comb(a,b) if b<=a else 0
    return (-1)**b * math.comb(-a+b-1,b)


def verify(path):
    data=json.loads(Path(path).read_text())
    m=data['m']; n=m+2; N=n+1
    assert N<63
    mod=1<<N
    shape=(6,min(2*m,n)+1,n+1)
    def zeros():
        return np.zeros(shape,dtype=np.int64)
    def polynomial(words):
        out=zeros()
        for i,j,k,c in words:
            assert 0<=i<6 and i+j+k<=n
            out[i,j,k]+=c%mod
        return out
    @cache
    def binomial_column(s,k):
        return np.array([choose(s,j)%mod for j in range(k)],dtype=np.int64)
    def character(a,b,c):
        u,v,w=(binomial_column(s,k) for s,k in zip((a,b,c),shape))
        return u[:,None,None]*v[None,:,None]*w[None,None,:]
    @cache
    def translate(s,limit):
        return np.array([[choose(s,i-j)%mod for j in range(limit)] for i in range(limit)],dtype=np.int64)
    @cache
    def substitution(s,limit):
        return np.array([[sum((-1)**(j-k)*choose(j,k)*choose(s*k,i) for k in range(j+1))%mod
                          for j in range(limit)] for i in range(limit)],dtype=np.int64)
    def apply_axes(s,P,matrix):
        for axis,(power,limit) in enumerate(zip(s,shape)):
            if matrix is translate and not power:
                continue
            P=np.moveaxis(np.tensordot(matrix(power,limit),P,axes=(1,axis)),0,axis)
        return P
    def multiply_cannibalistic(P,roots):
        for exponents,mult in roots:
            for _ in range(mult):
                q=apply_axes(tuple(-x for x in exponents),P,translate)
                P=P+q+apply_axes(tuple(-2*x for x in exponents),P,translate)
        return P
    P,Q=polynomial(data['psi']),polynomial(data['norm'])
    K=zeros()
    for a in range(3):
        for b in range(m+1):
            K+=((choose(2,a)*choose(m,b))%mod)*character(a,b,n-a-b)
    barred=apply_axes((-1,-1,-1),Q,substitution)
    indexed=K+pow(3,N,mod)*P-Q-apply_axes((-6,-m-1,n),barred,translate)
    # theta=(2-3u+u²+mH)T -6H_x -(2m+1)H + (N+2), u=H_x+H_x^-1-2.
    negative=[((1,0,1),7),((-1,0,1),7),((1,0,0),6),((0,1,0),2*m+1)]
    positive=[((2,0,1),1),((-2,0,1),1),((0,0,1),14),((0,1,1),m)]
    left=multiply_cannibalistic(indexed,negative)
    right=pow(3,N+2,mod)*multiply_cannibalistic(apply_axes((3,3,3),P,substitution),positive)
    diff=left-right; checked=0
    for index in np.ndindex(shape):
        j=sum(index)
        if j<=n:
            assert int(diff[index])% (1<<(N-j))==0,(m,index,int(diff[index])%(1<<(N-j)))
            checked+=1
    print(m,checked,'graded signed-binomial congruences verified',flush=True)

for name in sys.argv[1:]:
    verify(name)
