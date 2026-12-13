"""Independent original-(t,v) scalar action for the Baer E4+N4 audit.

No repository imports. S_selector^n(t^j v^h) is the coefficient of s^n in
t^j v^h (1+st)^(j+selector) (1+sv)^(h-177) (1+s(t+v))^88,
with literal t^512=v^177=0. All degrees here are half degrees.
"""
from functools import lru_cache

def choose(a,b):return b>=0 and (a&b)==b

@lru_cache(None)
def subsets(n):
    out=[];s=n
    while True:
        out.append(s)
        if not s:return tuple(out)
        s=(s-1)&n

FIXED=tuple((c,w) for c in subsets(88) for w in subsets(c))
TMASK=(1<<512)-1

def basis(e):return range(max(0,e-176),min(511,e)+1)

@lru_cache(220000)
def action(n,e,j,selector=120):
    if n<0:return 0
    h=e-j;out=0
    if not 0<=j<512 or not 0<=h<177 or e+n>687:return 0
    for c,w in FIXED:
        if c>n:continue
        for u in subsets(j+selector):
            z=n-c-u
            if z<0 or not choose(h-177,z):continue
            jj=j+u+w;hh=h+z+c-w
            if jj<512 and hh<177:out ^= 1<<jj
    return out

def actpoly(n,e,m,selector=120):
    out=0
    while m:
        z=m&-m;j=z.bit_length()-1;m^=z
        out ^= action(n,e,j,selector)
    return out

def cross(n,e,m):
    # S120^(n-4)+S116^(n-4)=t^4 S116^(n-8).
    return (actpoly(n-8,e,m,116)<<4)&TMASK if n>=8 else 0

class Normalizer:
    def __init__(self,D):
        self.D=D;self.powers=tuple(1<<i for i in range(D.bit_length()))
        self.coords=[(n,j) for n in self.powers for j in basis(D-n)]
        self.index={x:i for i,x in enumerate(self.coords)}
        self.cache={}
    def mono(self,n,j):
        if not n:return 0
        key=(n,j)
        if key in self.cache:return self.cache[key]
        if n&(n-1)==0:out=1<<self.index[(n,j)]
        else:
            a=n&-n;b=n-a;e=self.D-n
            assert choose(b-1,a)
            out=self.poly(a,action(b,e,j))
            for k in range(1,a//2+1):
                if choose(b-k-1,a-2*k):out ^= self.poly(n-k,action(k,e,j))
        self.cache[key]=out
        return out
    def poly(self,n,m):
        out=0
        while m:
            z=m&-m;j=z.bit_length()-1;m^=z
            out ^= self.mono(n,j)
        return out
    def row(self,a,b,j):
        e=self.D-a-b
        out=self.poly(a,action(b,e,j))
        for k in range(a//2+1):
            if choose(b-k-1,a-2*k):out ^= self.poly(a+b-k,action(k,e,j))
        return out

def eliminate(columns):
    piv={}
    for x in columns:
        while x:
            b=x.bit_length()-1
            if b not in piv:piv[b]=x;break
            x ^= piv[b]
    return piv

def dual_separator(piv,w):
    x=w
    while x and x.bit_length()-1 in piv:x ^= piv[x.bit_length()-1]
    if not x:return None
    lam=1<<(x.bit_length()-1)
    # Each pivot row has its other coordinates strictly below its pivot.
    for b,row in sorted(piv.items()):
        if (lam&row).bit_count()%2:lam ^= 1<<b
    assert (lam&w).bit_count()%2==1
    assert all((lam&row).bit_count()%2==0 for row in piv.values())
    return lam
