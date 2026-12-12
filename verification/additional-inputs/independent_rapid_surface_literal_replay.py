"""Independent literal full-A replay and actual selector projection of small probes.

The producer supplies only the primary and selected ordinary Adem inputs. This
verifier rebuilds the original numerator roots and denominator series, compiles
all positive bars, and evaluates the whole actual differential directly.
"""
from pathlib import Path
from functools import lru_cache
from itertools import product
from math import comb
import argparse
import hashlib
import json
import time

OUT=Path(__file__).resolve().parent


def pc(n,k):
    if k<0:return 0
    return (comb(k-n-1,k)&1) if n<0 else ((comb(n,k)&1) if k<=n else 0)


def flip(s,z):
    if z in s:s.remove(z)
    else:s.add(z)


class Module:
    def __init__(self,weights,denominators,caps,D):
        self.weights=weights;self.denominators=denominators;self.caps=caps;self.D=D
        self.n=len(caps);self.t=self.n-1;self.zero=(0,)*self.n
        twist={self.zero}
        for j,(m,d) in enumerate(zip(weights,denominators)):
            bit=1
            while bit<=m:
                if bit&m:
                    factor={self.zero,self.mon(j,bit),self.mon(self.t,bit)}
                    twist=self.mul(twist,factor)
                bit*=2
            factor={self.mon(j,k) for k in range(min(caps[j]-1,D)+1) if pc(-d,k)}
            twist=self.mul(twist,factor)
        self.twist=twist
        self.twist_degree={d:tuple(v for v in twist if sum(v)==d) for d in range(D+1)}

    def mon(self,j,k):
        a=[0]*self.n;a[j]=k;return tuple(a)

    def valid(self,z):
        return sum(z)<=self.D and all(0<=a<c for a,c in zip(z,self.caps))

    def mul(self,p,q):
        out=set()
        for a in p:
            for b in q:
                v=tuple(x+y for x,y in zip(a,b))
                if self.valid(v):flip(out,v)
        return out

    @lru_cache(None)
    def sq(self,n,m):
        if n==0:return frozenset((m,))
        choices=[tuple(k for k in range(min(e,n)+1) if pc(e,k)) for e in m]
        out=set()
        for v in product(*choices):
            left=n-sum(v)
            if left<0:continue
            for w in self.twist_degree[left]:
                z=tuple(a+b+c for a,b,c in zip(m,v,w))
                if self.valid(z):flip(out,z)
        return frozenset(out)


def pair(a,b):
    if a>=2*b:return {(a,b)}
    return {(a+b-j,j) if j else (a+b,) for j in range(a//2+1) if pc(b-j-1,a-2*j)}


def d2(M,C,actual=False):
    out=set()
    for a,b,*v in C:
        m=tuple(v)
        for word in pair(a,b):flip(out,(word,m))
        if not actual or b%2==0:
            for z in M.sq(b//2 if actual else b,m):flip(out,((a,),z))
    return out


class Compiler:
    def __init__(self,M):self.M=M
    @lru_cache(None)
    def H(self,n,m):
        if n&(n-1)==0:return frozenset()
        a=n&-n;b=n-a;out={(a,b,*m)}
        for j in range(1,a//2+1):
            if pc(b-j-1,a-2*j):
                flip(out,(n-j,j,*m))
                for v in self.M.sq(j,m):out.symmetric_difference_update(self.H(n-j,v))
        return frozenset(out)
    def L(self,a,b,m):
        assert a<2*b
        out={(a,b,*m)}
        for v in self.M.sq(b,m):out.symmetric_difference_update(self.H(a,v))
        for j in range(a//2+1):
            if pc(b-j-1,a-2*j):
                if j:flip(out,(a+b-j,j,*m))
                for v in self.M.sq(j,m):out.symmetric_difference_update(self.H(a+b-j,v))
        return out


def lift(C):
    ans=set();corrections=0
    for a,b,*m in C:
        flip(ans,(2*a,2*b,*m))
        if a<2*b:
            for j in range((a-1)//2+1):
                if pc(b-j-1,a-2*j-1):
                    corrections+=1;flip(ans,(2*a+2*b-2*j-1,2*j+1,*m))
    return ans,corrections


def save(name,rows):
    text=json.dumps(sorted(rows),separators=(',',':'));p=OUT/name;p.write_text(text)
    return {'file':name,'terms':len(rows),'bytes':len(text.encode()),'sha256':hashlib.sha256(text.encode()).hexdigest()}


def run(b):
    start=time.monotonic();path=OUT/f'RAPID_SURFACE_4_APPEND_{b}_FULL_ADEM.json'
    data=json.loads(path.read_text());D=b+8
    assert data['primary_identically_zero'] and data['D']==D
    M=Module((2,4,b),(6,10,2*b+1),(6,10,2*b+1,D+1),D)
    P={(D-i-j-k,i,j,k,0) for i in (0,2) for j in (1,2,3,5)
       for k in range(b+1) if pc(2*b-k,k)}
    assert P==set(map(tuple,data['primary']))
    C=set();compiler=Compiler(M)
    for n,*m in P:C.symmetric_difference_update(compiler.H(n,tuple(m)))
    for a,c,*m in data['selected_complete_Adem_rows']:
        assert a>0 and c>0 and a+c+sum(m)==D and M.valid(tuple(m))
        C.symmetric_difference_update(compiler.L(a,c,tuple(m)))
    assert all(a>0 and c>0 and a+c+sum(m)==D for a,c,*m in C)
    residual=d2(M,C)^{((a,),tuple(m)) for a,*m in P}
    assert not residual,('halved residual',len(residual))
    A,nc=lift(C)
    residual_actual=d2(M,A,True)^{((2*a,),tuple(m)) for a,*m in P}
    assert not residual_actual,('actual residual',len(residual_actual))
    module_boundary=set()
    for a,*m in P:module_boundary.symmetric_difference_update(M.sq(a,tuple(m)))
    assert not module_boundary
    print(json.dumps({'phase':'literal original surface accepted','b':b,'halved_bars':len(C),'actual_bars':len(A)}),flush=True)
    projected=set()
    for a,c,i,j,k,e in A:
        if j in (5,9):flip(projected,(a,c,i,k,e+j-5))
    Ppoint={(b+3-i-k,i,k,0) for i in (0,2) for k in range(b+1) if pc(2*b-k,k)}
    point=Module((2,b),(6,2*b+1),(6,2*b+1,b+4),b+3)
    assert all(a>0 and c>0 and a+c+2*(i+k+e)==2*(b+3) and point.valid((i,k,e))
               for a,c,i,k,e in projected)
    point_residual=d2(point,projected,True)^{((2*a,),tuple(m)) for a,*m in Ppoint}
    assert not point_residual,('point residual',len(point_residual))
    rec={'schema':'gp-independent-rapid-surface-and-projected-point-literal-full-A-v1',
         'b':b,'old_N':8,'surface_D':D,'point_D':b+3,'all_checks_passed':True,
         'full_original_roots_retained':True,'Thom_terms':len(M.twist),
         'selected_Adem_inputs':len(data['selected_complete_Adem_rows']),
         'surface_primary_terms':len(P),'point_primary_terms':len(Ppoint),
         'halved_boundary_residual':0,'actual_surface_boundary_residual':0,
         'actual_point_boundary_residual':0,'surface_primary_module_boundary':0,
         'actual_odd_correction_occurrences':nc,
         'half_surface':save(f'SURFACE_4_{b}_LITERAL_HALF_TWO_CHAIN.json',C),
         'actual_surface':save(f'SURFACE_4_{b}_LITERAL_ACTUAL_TWO_CHAIN.json',A),
         'actual_point':save(f'POINT{b}_LITERAL_ACTUAL_TWO_CHAIN.json',projected),
         'source_certificate_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
         'verifier_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         'elapsed_seconds':time.monotonic()-start,
         'scope':'Exact full actual boundaries for these two finite models; uniform rapid propagation is not inferred.'}
    (OUT/f'INDEPENDENT_RAPID_SURFACE_{b}_LITERAL_REPLAY.json').write_text(json.dumps(rec,indent=2))
    print(json.dumps(rec),flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--b',type=int,required=True)
    run(ap.parse_args().b)
