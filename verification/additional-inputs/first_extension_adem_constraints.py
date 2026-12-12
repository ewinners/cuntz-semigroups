#!/usr/bin/env python3
"""First Steenrod extensions by direct Adem constraints, after degree halving.

This is independent of the archived Milnor/minimal-resolution engine. The
middle object of a first extension is specified by the top coefficients of
the square generators. Every Adem relation landing in the new top degree is
imposed as an exact F2 linear equation. Gauge rank gives Ext1 dimension; a
functional is identically zero precisely when it belongs to the row span of
the equations. This computes first extension algebra, never permanence.
"""
from pathlib import Path
from functools import lru_cache
from itertools import product
from math import comb
import argparse, hashlib, json, time

ROOT=Path(__file__).resolve().parents[2]


def bits(v):
    while v:
        b=v & -v
        yield b.bit_length()-1
        v ^= b


def toggle(s,z):
    if z in s:s.remove(z)
    else:s.add(z)


def mult(p,q,limits,top):
    out=set()
    for a in p:
        for b in q:
            z=tuple(x+y for x,y in zip(a,b))
            if sum(z)<=top and all(x<=lim for x,lim in zip(z,limits)):
                toggle(out,z)
    return out


def mono(length,entries):
    z=[0]*length
    for i,v in entries.items():z[i]=v
    return tuple(z)


@lru_cache(None)
def submasks(n):
    vals=[];i=n
    while True:
        vals.append(i)
        if not i:return tuple(sorted(vals))
        i=(i-1)&n


class RealThomModule:
    def __init__(self,weights):
        self.weights=tuple(weights);self.m=sum(weights);self.top=self.m+3
        self.length=len(weights)+2
        self.limits=(5,)+tuple(2*m for m in weights)+(self.m+3,)
        self.basis=sorted([z for z in product(*(range(min(l,self.top)+1) for l in self.limits))
                           if sum(z)<=self.top],key=lambda z:(sum(z),z))
        self.index={z:i for i,z in enumerate(self.basis)}
        self.degrees=[sum(z) for z in self.basis]
        self.by_degree={d:[i for i,e in enumerate(self.degrees) if e==d]
                        for d in range(self.top+1)}
        q=self.length;t=q-1
        twist={mono(q,{}),mono(q,{t:2}),mono(q,{0:2,t:2}),mono(q,{0:4})}
        for i,m in enumerate(weights,1):
            num={mono(q,{i:a,t:b}) for a in range(m+1) for b in range(m+1-a)
                 if comb(m,a)*comb(m-a,b)%2}
            inv={mono(q,{i:j}) for j in range(min(2*m,self.top)+1)
                 if comb(2*m+j,j)%2}
            twist=mult(mult(twist,num,self.limits,self.top),inv,self.limits,self.top)
        self.twist=twist
        self.twist_by_degree={d:tuple(z for z in twist if sum(z)==d)
                              for d in range(self.top+1)}

    @lru_cache(None)
    def square_column(self,n,j):
        if not n:return 1<<j
        if self.degrees[j]+n>self.top:return 0
        e=self.basis[j];out=0
        choices=[tuple(v for v in submasks(k) if v<=n) for k in e]
        for ds in product(*choices):
            left=n-sum(ds)
            if left<0:continue
            for w in self.twist_by_degree[left]:
                z=tuple(a+b+c for a,b,c in zip(e,ds,w))
                k=self.index.get(z)
                if k is not None:out ^= 1<<k
        return out

    def square(self,n,v):
        out=0
        for j in bits(v):out ^= self.square_column(n,j)
        return out


class FirstExtension:
    def __init__(self,module):
        self.module=module;self.N=module.top
        self.generators=[1<<k for k in range(self.N.bit_length()) if 1<<k<=self.N]
        self.variables=[(sq,j) for sq in self.generators for j in module.by_degree[self.N-sq]]
        self.variable_index={z:i for i,z in enumerate(self.variables)}
        self.constraint_meta=[];self.pivots={};self.constraint_count=0

    @lru_cache(None)
    def functional_column(self,n,j):
        assert n>0 and self.module.degrees[j]+n==self.N
        if n & (n-1)==0:return 1<<self.variable_index[(n,j)]
        a=n & -n;b=n-a
        assert a<2*b and comb(b-1,a)%2==1
        out=self.functional(a,self.module.square_column(b,j))
        for t in range(1,a//2+1):
            if comb(b-1-t,a-2*t)%2:
                out ^= self.functional(n-t,self.module.square_column(t,j))
        return out

    def functional(self,n,v):
        out=0
        for j in bits(v):out ^= self.functional_column(n,j)
        return out

    def reduce(self,v,witness=0):
        while v:
            p=v.bit_length()-1
            if p not in self.pivots:break
            row,certificate=self.pivots[p]
            v ^= row;witness ^= certificate
        return v,witness

    def impose_adem(self):
        for total in range(2,self.N+1):
            for a in range(1,total):
                b=total-a
                if a>=2*b:continue
                for j in self.module.by_degree[self.N-total]:
                    self.constraint_count += 1
                    v=self.functional(a,self.module.square_column(b,j))
                    for t in range(a//2+1):
                        if comb(b-1-t,a-2*t)%2:
                            v ^= self.functional(total-t,self.module.square_column(t,j))
                    if not v:continue
                    k=len(self.constraint_meta)
                    self.constraint_meta.append((a,b,j))
                    v,w=self.reduce(v,1<<k)
                    if v:self.pivots[v.bit_length()-1]=(v,w)

    def gauge_rank(self):
        rows={j:0 for j in self.module.by_degree[self.N]}
        for k,(sq,j) in enumerate(self.variables):
            for out in bits(self.module.square_column(sq,j)):
                rows[out] ^= 1<<k
        piv={}
        for row in rows.values():
            while row:
                p=row.bit_length()-1
                if p not in piv:piv[p]=row;break
                row ^= piv[p]
        # Every change of top lift must satisfy every Adem equation.
        for row in rows.values():
            assert all((row & equation).bit_count()%2==0 for equation,_ in self.pivots.values())
        return len(piv)

    def primary(self):
        q=self.module.length
        wu={mono(q,{}),mono(q,{0:2})}
        for i,m in enumerate(self.module.weights,1):
            v={mono(q,{i:j}) for j in range(m+1) if comb(2*m-j,j)%2}
            wu=mult(wu,v,self.module.limits,self.N)
        f=0;image=0;terms=[]
        for z in sorted(wu):
            sq=self.N-sum(z)
            if sq<0:continue
            j=self.module.index[z]
            if sq==0:
                # Sq0 is the identity on the chosen top lift, with no extra coefficient.
                image ^= 1<<j
            else:
                f ^= self.functional_column(sq,j)
                image ^= self.module.square_column(sq,j)
            terms.append({'Sq':sq,'monomial':z})
        assert image==0,'The actual Wu-transposed primary must be a zero relation.'
        residual,witness=self.reduce(f)
        if not residual:
            check=0
            for k in bits(witness):
                a,b,j=self.constraint_meta[k]
                row=self.functional(a,self.module.square_column(b,j))
                for t in range(a//2+1):
                    if comb(b-1-t,a-2*t)%2:
                        row ^= self.functional(a+b-t,self.module.square_column(t,j))
                check ^= row
            assert check==f
        return {'relation_image_zero':True,'terms':terms,
                'functional_variable_mask_hex':hex(f),
                'residual_mask_hex':hex(residual),'identically_zero':not residual,
                'constraint_witness':[{'a':self.constraint_meta[k][0],
                                       'b':self.constraint_meta[k][1],
                                       'monomial':self.module.basis[self.constraint_meta[k][2]]}
                                      for k in bits(witness)] if not residual else None}


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--weights',required=True)
    args=ap.parse_args();weights=tuple(map(int,args.weights.split(',')))
    assert weights and all(m>0 for m in weights)
    start=time.monotonic();module=RealThomModule(weights)
    print(json.dumps({'stage':'module','weights':weights,'dimension':len(module.basis),
                      'half_degree':module.top,'twist_terms':len(module.twist)}),flush=True)
    extension=FirstExtension(module)
    extension.impose_adem()
    print(json.dumps({'stage':'constraints','variables':len(extension.variables),
                      'relations_checked':extension.constraint_count,
                      'rank':len(extension.pivots)}),flush=True)
    gauge=extension.gauge_rank();primary=extension.primary()
    report={'scope':__doc__,'weights':weights,'total_multiplicity':sum(weights),
            'original_degree':2*module.top,'halved_degree':module.top,
            'module_dimension':len(module.basis),'twist':sorted(module.twist),
            'extension_variables':len(extension.variables),
            'adem_relations_checked':extension.constraint_count,
            'nonzero_adem_relations':len(extension.constraint_meta),
            'constraint_rank':len(extension.pivots),'gauge_rank':gauge,
            'Ext1_dimension':len(extension.variables)-len(extension.pivots)-gauge,
            'primary':primary,
            'variable_convention':'Sq powers of two ascending, then monomials sorted by (degree,tuple)',
            'variables':[{'Sq':sq,'monomial':module.basis[j]} for sq,j in extension.variables],
            'square_cache':module.square_column.cache_info()._asdict(),
            'functional_cache':extension.functional_column.cache_info()._asdict(),
            'dependencies':[{'path':str(Path(__file__).resolve().relative_to(ROOT)),
                             'sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}],
            'elapsed_seconds':time.monotonic()-start}
    directory=ROOT/'build/auxiliary';directory.mkdir(parents=True, exist_ok=True)
    out=directory/('ADEM_EXTENSION_'+'_'.join(map(str,weights))+'.json')
    out.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'path':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
                      'elapsed_seconds':report['elapsed_seconds'],'Ext1_dimension':report['Ext1_dimension'],
                      'primary_identically_zero':primary['identically_zero'],
                      'witness_relations':len(primary['constraint_witness'] or [])},indent=2),flush=True)


if __name__=='__main__':main()
