#!/usr/bin/env python3
"""Test seven explicit positive Gamma2 transports, not an Ext resolution."""
from pathlib import Path
from functools import lru_cache
from itertools import product
from math import comb
import json,hashlib,time

ROOT=Path(__file__).resolve().parents[2]
SOURCE=Path(__file__).with_name('POSITIVE_SINGER_TWO_CHAIN_4_10_ENLARGED_PRIMARY.json')
EXPECTED='93c2801ae522725f569ae0e2611c9aa94ec33bc32001e6c7d01a4a2c753c10c5'
assert hashlib.sha256(SOURCE.read_bytes()).hexdigest()==EXPECTED
raw=json.loads(SOURCE.read_text());chain=raw['Gamma2_terms']
N=26;limits=(5,9,20,16,26);zero=(0,)*5;start=time.monotonic()

def toggle(s,x):
    if x in s:s.remove(x)
    else:s.add(x)

def mul(p,q):
    out=set()
    for a in p:
        for b in q:
            z=tuple(x+y for x,y in zip(a,b))
            if sum(z)<=N and all(v<=cap for v,cap in zip(z,limits)):toggle(out,z)
    return out

def numerator(index,m):
    out=set()
    for a in range(m+1):
        for b in range(m+1-a):
            if a+b>N or not (comb(m,a)*comb(m-a,b)&1):continue
            z=[0]*5;z[index]=a;z[4]=b
            if all(v<=cap for v,cap in zip(z,limits)):out.add(tuple(z))
    return out

def inverse(index,m):
    out=set()
    for a in range(min(N,limits[index])+1):
        if comb(m+a-1,a)&1:
            z=[0]*5;z[index]=a;out.add(tuple(z))
    return out

W={zero}
for i,m,tan in ((0,2,6),(1,4,10),(2,10,21),(3,8,17)):
    W=mul(mul(W,numerator(i,m)),inverse(i,tan))
Wdeg={d:tuple(z for z in W if sum(z)==d) for d in range(N+1)}
print(json.dumps({'stage':'twist','terms':len(W),'seconds':time.monotonic()-start}),flush=True)

@lru_cache(None)
def subsets(n):
    return tuple(k for k in range(n+1) if (k&n)==k)

@lru_cache(None)
def sq(q,mon):
    if q<0 or sum(mon)+q>N:return frozenset()
    if q==0:return frozenset({mon})
    out=set()
    for inc in product(*(subsets(a) for a in mon)):
        k=sum(inc)
        if k>q:continue
        for z in Wdeg[q-k]:
            value=tuple(a+b+c for a,b,c in zip(mon,inc,z))
            if all(a<=cap for a,cap in zip(value,limits)):toggle(out,value)
    return frozenset(out)

def boundary(c0,c1,coefficient_shifts):
    result=set()
    for term in chain:
        a=term['c0_exponent']+c0;b=term['c1_exponent']+c1
        assert b>=0 and 2*a+b>=0
        x,y,z,t=term['monomial']
        for dw,dt in coefficient_shifts:
            mon=(x,y,z,dw,t+dt)
            assert 3*a+2*b+sum(mon)+2==N
            if any(v>cap for v,cap in zip(mon,limits)):continue
            for h in subsets(b):
                op=a+h+1
                if op<0:continue
                upower=2*a+2*b-h
                for value in sq(op,mon):toggle(result,(upower,value))
    return result

target=set()
for x in (0,2):
    for y in (1,2,3,5):
        for z in range(11):
            if not comb(20-z,z)&1:continue
            for w in (0,1,2,4,8):
                mon=(x,y,z,w,0);target.add((N-1-sum(mon),mon))
assert len(target)==320 and all(u>=0 for u,m in target)

specs=[{'label':f'c0^{a} c1^{(8-3*a)//2}','c0':a,'c1':(8-3*a)//2,'shifts':[(0,0)]}
       for a in range(-8,3,2)]
specs.append({'label':'(w+t)^8','c0':0,'c1':0,'shifts':[(8,0),(0,8)]})
rows=[];summaries=[];pivots={}
for i,spec in enumerate(specs):
    row=boundary(spec['c0'],spec['c1'],spec['shifts']);rows.append(row)
    work=set(row);witness=1<<i
    while work:
        lead=max(work)
        if lead not in pivots:
            pivots[lead]=(set(work),witness);break
        old,wo=pivots[lead];work.symmetric_difference_update(old);witness^=wo
    summaries.append({'label':spec['label'],'boundary_terms':len(row),
                      'equals_primary':row==target})
    print(json.dumps({'stage':'candidate','number':i+1,**summaries[-1],
                      'seconds':time.monotonic()-start}),flush=True)
remaining=set(target);witness=0
while remaining:
    lead=max(remaining)
    if lead not in pivots:break
    row,wr=pivots[lead];remaining.symmetric_difference_update(row);witness^=wr
report={'scope':__doc__,'source':{'path':str(SOURCE.relative_to(ROOT)),'sha256':EXPECTED},
        'weights':[4,10,8],'enlarged_factor':1,'total_degree':N,
        'candidate_specs':specs,'candidate_summaries':summaries,
        'candidate_span_rank':len(pivots),'target_terms':len(target),
        'primary_in_this_candidate_span':not remaining,'combination_mask':witness,
        'residual_terms':len(remaining),'first_residual_terms':sorted(remaining)[:20],
        'square_cache':sq.cache_info()._asdict(),'twist_terms':len(W),
        'elapsed_seconds':time.monotonic()-start,
        'driver_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
out=ROOT/'build/auxiliary/SEVEN_POSITIVE_SINGER_APPEND_CANDIDATES.json'
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'path':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
                  'span_rank':len(pivots),'primary_in_candidate_span':not remaining,
                  'seconds':report['elapsed_seconds']},indent=2),flush=True)
