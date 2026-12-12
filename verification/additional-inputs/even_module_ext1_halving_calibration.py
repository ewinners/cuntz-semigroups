#!/usr/bin/env python3
"""Validate the exact even-module Ext^1 halving on a nonzero and a zero primary.

This is a transport check using the already audited Steenrod/free-cover engine.
It does not claim a second engine or a uniform repeated-line vanishing theorem.
"""
from pathlib import Path
from math import comb
import contextlib, hashlib, importlib.util, io, json, sys, time

sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[2]
SPLIT=Path(__file__).with_name('cartan_boundary_definitions.py')
spec=importlib.util.spec_from_file_location('half_primary_split_defs',SPLIT)
split=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=split
spec.loader.exec_module(split)
defs=split.defs
core=split.core

class HalfModule:
    def __init__(self,raw):
        self.original=raw
        self.n=raw.n//2
        self.basis=raw.basis
        self.index=raw.index
        self.degrees=[d//2 for d in raw.degrees]
        self.name='Halved '+raw.name
        self.twist=raw.twist
        self.limits=raw.limits
        self.length=raw.length
    def apply(self,sq,value):
        return self.original.apply(2*sq,value)

def binom(n,k):
    return comb(n,k) if 0<=k<=n else 0

def check_adem(raw):
    checks=0
    N=raw.n
    for i,d in enumerate(raw.degrees):
        for b in range(1,N-d+1):
            for a in range(1,min(2*b,N-d-b+1)):
                if a+b+d>N: continue
                v=1<<i
                left=raw.apply(a,raw.apply(b,v))
                right=0
                for j in range(a//2+1):
                    if binom(b-j-1,a-2*j)%2:
                        right ^= raw.apply(a+b-j,raw.apply(j,v))
                assert left==right,(raw.name,i,a,b,left,right)
                checks+=1
    return checks

def run(m,expected_dimension,expected_nonzero):
    started=time.monotonic()
    raw=HalfModule(split.SplitThom((m,)))
    N=raw.n
    core.configure_algebra('full',N)
    checks=check_adem(raw)
    module=defs.AdaptedModule(raw,N)
    with contextlib.redirect_stdout(io.StringIO()):
        res=core.resolution(module,1,N,raw.name)
    P0,P1=res
    wu={(0,0,0),(2,0,0)}
    vy={(0,j,0) for j in range(m+1) if comb(2*m-j,j)%2}
    wu=defs.multiply(wu,vy,raw.limits)
    relation=0
    terms=[]
    for mon in sorted(wu):
        sq=N-sum(mon)
        if sq<0: continue
        value=1<<module.index[raw.index[mon]]
        relation ^= P0.act(P0.lift(N-sq,value),core.AI[(sq,0,0,0)])
        terms.append([sq,list(mon)])
    assert P0.apply(relation)==0
    witness=P1.lift(N,relation)
    first=[j for j,(d,_) in enumerate(P1.gens) if d==N]
    row=[int(bool(witness & (1<<P1.index[(j,0)]))) for j in first]
    assert len(first)==expected_dimension,(m,len(first),expected_dimension)
    assert bool(any(row))==expected_nonzero,(m,row,expected_nonzero)
    return {'m':m,'base_projective_dimension':2*m,
            'original_relation_degree':2*N,'halved_relation_degree':N,
            'module_dimension':module.dim,'algebra_dimension':core.NA,
            'adem_checks':checks,'first_dimension':len(first),
            'primary_row':row,'relation_zero':True,
            'expected_original_dimension':expected_dimension,
            'expected_original_nonzero':expected_nonzero,
            'transport_calibration_passes':True,
            'halved_relation_terms':terms,
            'elapsed_seconds':time.monotonic()-started}

reports=[run(2,1,True),run(6,6,False)]
result={'scope':__doc__,'reports':reports,
        'dependencies':[{'path':str(p.relative_to(ROOT)),
                         'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
                        for p in (Path(__file__),SPLIT,split.DRIVER,defs.CORE,defs.ADAPTOR)]}
out=ROOT/'build/auxiliary/EVEN_MODULE_EXT1_HALVING_CALIBRATION.json'
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({'path':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
                  'reports':reports},indent=2))

