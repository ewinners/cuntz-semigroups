#!/usr/bin/env python3
"""Formal all-pair primary at the first CP^(2M) boundary.

The only output is a full-Steenrod first-extension character. Actual bundle
models and origin normalizations require separate geometric proofs. No
permanence, integral existence, or absolute positivity is inferred here.
"""
from pathlib import Path
import hashlib, importlib.util, json, argparse, sys, time
from math import comb

sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[2]
DRIVER=Path(__file__).with_name('cartan_boundary_definitions.py')
spec=importlib.util.spec_from_file_location('general_pair_first_definitions',DRIVER)
defs=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=defs
spec.loader.exec_module(defs)
core=defs.core


class BoundaryThom(defs.Thom):
    def __init__(self,m):
        self.m=m;self.n=2*m+6
        self.limits=(5,2*m,m+4)
        self.name=f'M={m} CP{2*m} all-pair first boundary'
        self.basis=sorted([(i,j,k) for i in range(6) for j in range(2*m+1)
                           for k in range(m+5) if i+j+k<=self.n//2],
                          key=lambda z:(sum(z),z))
        self.index={z:i for i,z in enumerate(self.basis)}
        self.degrees=[2*sum(z) for z in self.basis]
        base={(0,0,0),(0,0,2),(2,0,2),(4,0,0)}
        numerator={(0,a,b) for a in range(m+1) for b in range(m+1-a)
                   if comb(m,a)*comb(m-a,b)%2}
        inverse={(0,j,0) for j in range(2*m+1) if comb(2*m+j,j)%2}
        self.twist=defs.multiply(defs.multiply(base,numerator,self.limits),inverse,self.limits)


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--m',type=int,required=True)
    m=ap.parse_args().m;N=2*m+6
    assert m>=1 and N<31
    start=time.monotonic();core.configure_algebra('full',N)
    raw=BoundaryThom(m);module=defs.AdaptedModule(raw,N)
    res=core.resolution(module,1,N,raw.name)
    vy={(0,j,0) for j in range(m+1) if comb(2*m-j,j)%2}
    v=defs.multiply({(0,0,0),(2,0,0)},vy,raw.limits)
    character=defs.evaluate_relation(raw,module,res,v)
    first=[j for j,(d,_) in enumerate(res[1].gens) if d==N]
    result={'scope':__doc__,'m':m,'base_projective_dimension':2*m,
            'pair_auxiliary_dimension':m+4,'skeleton':N,'algebra_cutoff':N,
            'module_dimension':module.dim,'algebra_dimension':core.NA,
            'twist':sorted(raw.twist),'first_generator_indices':first,
            'primary':character,'P0':[{'index':j,'degree':d,
              'support':[raw.basis[module.keep[k]] for k in core.bits(v)]}
              for j,(d,v) in enumerate(res[0].gens)],
            'first_generators':[{'index':j,'differential':[[res[0].names[k][0],list(core.MON[res[0].names[k][1]])]
             for k in core.bits(res[1].gens[j][1])]} for j in first],
            'dependencies':[{'path':str(p.relative_to(ROOT)),
              'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
              for p in (DRIVER,defs.CORE,defs.ADAPTOR,Path(__file__))],
            'elapsed_seconds':time.monotonic()-start}
    out=ROOT/'build/auxiliary'/f'M{m}_CP{2*m}_PAIR_PRIMARY_FIRST_FUNCTIONAL.json'
    out.parent.mkdir(parents=True, exist_ok=True);out.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'output':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
                     'elapsed_seconds':result['elapsed_seconds'],'first_dimension':len(first),
                     'primary':{k:v for k,v in character.items() if k not in {'P0_relation','terms'}}},indent=2))


if __name__=='__main__':main()
