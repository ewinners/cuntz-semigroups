#!/usr/bin/env python3
"""Exact primitive-algebra sufficient gate for a genuine finite Euler quotient.

All degrees are halved. A zero residual is an explicit Koszul two-chain,
which the accompanying theorem lifts to ordinary Steenrod bars. A nonzero
residual detects only primitive-algebra Tor and proves no full-A or actual
nonvanishing. No auxiliary, spatial, or Euler cap is silently discarded.
"""
from functools import lru_cache
from itertools import product
from pathlib import Path
from math import comb
import argparse,hashlib,json,time

def flip(S,x):
    if x in S:S.remove(x)
    else:S.add(x)

def bits(v):
    while v:
        a=v&-v;yield a.bit_length()-1;v^=a

def parity(n,k):
    return 0 if k<0 or n<0 else int((k&~n)==0)

def wu(n):
    return tuple(j for j in range(n//2+1) if parity(n-j,j))

class EulerPrimitiveModel:
    def __init__(self,weights,b):
        self.weights=tuple(weights);self.b=b;self.N=sum(weights)+4;self.D=self.N+b
        assert weights and all(m>0 and m%2==0 for m in weights)
        assert b>self.N and b%2==0
        # Variables: x, enlarged y_1, remaining old y_i, t, u=z_new^2.
        self.old_caps=(5,2*weights[0]+1)+tuple(2*m for m in weights[1:])+(self.D,)
        self.eps=(0,0)+(1,)*(len(weights)-1)+(0,)
        self.t=len(self.old_caps)-1;self.u=self.t+1
        self.caps=self.old_caps+(b//2-1,)
        self.num_vars=len(self.caps)
        self.I=tuple(i for i in range(1,self.D.bit_length()) if 2**(i+1)-1<=self.D)

    def degree(self,e):return sum(e[:self.u])+2*e[self.u]
    def valid(self,e):return all(0<=a<=b for a,b in zip(e,self.caps))
    def add(self,e,j,d):
        f=list(e);f[j]+=d;return tuple(f)

    @lru_cache(None)
    def basis(self,n):
        if n<0:return ()
        out=[]
        spatial=self.caps[:self.t]
        for a in product(*(range(min(c,n)+1) for c in spatial)):
            rem=n-sum(a)
            if rem<0:continue
            for u in range(min(self.caps[self.u],rem//2)+1):
                t=rem-2*u
                if t<=self.caps[self.t]:out.append(a+(t,u))
        return tuple(sorted(out))

    def a_old(self,poly):
        out=set()
        for e in poly:
            for j,eps in enumerate(self.eps):
                if (e[j]+eps)%2:
                    f=self.add(e,j,1)
                    if self.valid(f):flip(out,f)
        return out

    @lru_cache(None)
    def P_column(self,i,e):
        k=2**i;d=2*k-1;out=set()
        for j,eps in enumerate(self.eps):
            if (e[j]+eps)%2:
                f=self.add(e,j,d)
                if self.valid(f):flip(out,f)
                g=self.add(e,j,1)
                for r in range(k):
                    f=self.add(self.add(g,self.u,r),self.t,2*(k-1-r))
                    if self.valid(f):flip(out,f)
        return frozenset(out)

    def P(self,i,poly):
        out=set()
        for e in poly:out.symmetric_difference_update(self.P_column(i,e))
        return out

    def mult(self,p,q):
        out=set()
        for e in p:
            for f in q:
                g=tuple(a+b for a,b in zip(e,f))
                if self.valid(g):flip(out,g)
        return out

    def monomial(self,j=None,d=0):
        e=[0]*self.num_vars
        if j is not None:e[j]=d
        return tuple(e)

    def old_primary(self):
        p={self.monomial(),self.monomial(0,2)}
        for j,m in enumerate(self.weights,1):
            f={self.monomial(j,d) for d in wu(2*m+(j==1))}
            p=self.mult(p,f)
        cy={self.monomial(1,2**h) for h in range(self.caps[1].bit_length()) if 2**h<=self.caps[1]}
        return self.mult(p,cy)

    def V_of_s(self,n):
        # s=u+t^2, so expand each V_n(s) with exact Lucas coefficients.
        out=set()
        for j in wu(n):
            for r in range(j+1):
                if parity(j,r):
                    f=self.add(self.monomial(self.u,r),self.t,2*(j-r))
                    if self.valid(f):flip(out,f)
        return out

    def projected_primary(self):
        old=self.old_primary()
        p=self.mult(old,self.V_of_s(self.b))
        p.symmetric_difference_update(self.mult(self.a_old(old),self.V_of_s(self.b-1)))
        return p

    def primitive_cycle(self):
        p=self.projected_primary()
        return tuple((i,e) for i in self.I for e in sorted(p) if self.degree(e)==self.D-(2**(i+1)-1))

    def H(self,i,poly):
        # g_i(R,s)=(R^(2^i-1)+s^(2^i-1))/(R+s).
        # E_j is the active parity projector e_j+eps_j=1.
        q=2**i-1;out=set()
        for e in poly:
            for j,eps in enumerate(self.eps):
                if (e[j]+eps)%2:
                    for r in range(q):
                        for u in range(r+1):
                            if parity(r,u):
                                f=self.add(self.add(self.add(e,j,2*(q-1-r)),self.u,u),self.t,2*(r-u))
                                if self.valid(f):flip(out,f)
        return out

def xor_action(M,chain):
    out=set()
    for i,e in chain:out.symmetric_difference_update(M.P_column(i,e))
    return out

def solve(M):
    start=time.monotonic()
    variables=tuple((i,e) for i in M.I for e in M.basis(M.D-(2**(i+1)-1)))
    index={v:k for k,v in enumerate(variables)}
    target=M.primitive_cycle();assert xor_action(M,target)==set()
    f=sum(1<<index[v] for v in target)
    piv={};rows=[];raw_count=0;nonzero_count=0
    def vector(chain):
        v=0
        for key in chain:v^=1<<index[key]
        return v
    def column(i,j,e):
        c=[(i,f) for f in M.P_column(j,e)]
        if i!=j:c.extend((j,f) for f in M.P_column(i,e))
        return vector(c)
    def reduce(v,w=0):
        while v:
            p=v.bit_length()-1
            if p not in piv:break
            a,b=piv[p];v^=a;w^=b
        return v,w
    for at,i in enumerate(M.I):
        for j in M.I[at:]:
            n=M.D-(2**(i+1)-1)-(2**(j+1)-1)
            for e in M.basis(n):
                raw_count+=1;v=column(i,j,e)
                if not v:continue
                nonzero_count+=1;k=len(rows);rows.append((i,j,e))
                v,w=reduce(v,1<<k)
                if v:piv[v.bit_length()-1]=(v,w)
    residual,cert=reduce(f)
    report={'schema':'gp-primitive-euler-quotient-gate-v1','old_weights':M.weights,'appended_b':M.b,'old_N':M.N,'D':M.D,'variable_order':'(primitive index, lexicographic x,y_i,t,u monomial)','caps':M.caps,'u_degree':2,'twist_parities':M.eps,'primitive_indices':M.I,'one_chain_dimension':len(variables),'koszul_two_columns':raw_count,'nonzero_two_columns':nonzero_count,'boundary_rank':len(piv),'primary_cycle_terms':len(target),'primary_cycle':[ [i,*e] for i,e in target ],'module_boundary_zero':True,'sufficient_primitive_gate_zero':not residual,'scope':'Only E(Q_1,Q_2,...) after the exact Q_0 quotient. Nonzero here is not full-A or actual nonvanishing.','seconds':time.monotonic()-start}
    if residual:
        free=residual.bit_length()-1;assert free not in piv
        witness=1<<free
        for pivot in sorted(piv):
            row,_=piv[pivot]
            if (row&witness).bit_count()%2:witness^=1<<pivot
        # Verify the entire retained raw matrix, not just its pivots.
        assert all((column(i,j,e)&witness).bit_count()%2==0 for i,j,e in rows)
        assert (witness&f).bit_count()%2==1
        report['dual_witness']=[[variables[k][0],*variables[k][1]] for k in bits(witness)]
        report['dual_witness_boundary_value']=0;report['dual_witness_primary_value']=1
    else:
        selected=[rows[k] for k in bits(cert)]
        check=0
        for i,j,e in selected:check^=column(i,j,e)
        assert check==f
        report['koszul_two_chain']=[[i,j,*e] for i,j,e in selected]
        report['koszul_two_chain_terms']=len(selected)
        report['koszul_boundary_equals_primary']=True
    return report

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--weights',default='4');ap.add_argument('--b',type=int,default=18);ap.add_argument('--out',default=None);ap.add_argument('--count-only',action='store_true');args=ap.parse_args()
    M=EulerPrimitiveModel(tuple(map(int,args.weights.split(','))),args.b)
    if args.count_only:
        print(json.dumps({'D':M.D,'I':M.I,'one_chain_dimension':sum(len(M.basis(M.D-(2**(i+1)-1))) for i in M.I),'koszul_two_columns':sum(len(M.basis(M.D-(2**(i+1)-1)-(2**(j+1)-1))) for a,i in enumerate(M.I) for j in M.I[a:])}));return
    r=solve(M);src=Path(__file__);r['source_sha256']=hashlib.sha256(src.read_bytes()).hexdigest()
    out=Path(args.out or src.with_name('PRIMITIVE_GATE_'+'_'.join(map(str,M.weights))+'_APPEND_'+str(M.b)+'.json'))
    out.write_text(json.dumps(r,indent=2)+'\n')
    print(json.dumps({k:v for k,v in r.items() if k not in ('dual_witness','primary_cycle','koszul_two_chain')},indent=2));print(str(out));print(hashlib.sha256(out.read_bytes()).hexdigest())

if __name__=='__main__':main()
