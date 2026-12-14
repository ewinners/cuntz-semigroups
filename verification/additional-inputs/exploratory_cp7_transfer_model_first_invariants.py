#!/usr/bin/env python3
"""Reconstruction of the missing CP7 Thom module from the published twist.

This is a new implementation, not recovery of the historical file bytes.
Regenerates the degree-14 relation table from a minimal resolution and
checks the result against the independently retained stem-13 certificate.
No Adams differential or geometric realization is inferred by this driver.
"""
from pathlib import Path
from math import comb
from itertools import product
import ast
import importlib.util
import json
import sys

LIMITS = (5, 7, 7)

def mul(a, b):
    out = set()
    for u in a:
        for v in b:
            w = tuple(i+j for i,j in zip(u,v))
            if all(i <= j for i,j in zip(w,(5,7,7))):
                out.symmetric_difference_update({w})
    return out

one = {(0,0,0)}
linear = one | {(0,1,0),(0,0,1)}
cube = mul(mul(linear,linear),linear)
twist = mul({(0,0,0),(0,0,2),(2,0,2),(4,0,0)},cube)

class ThreeVariableThom:
    def __init__(self):
        self.name = "CP7 actual-pair Thom module"
        self.basis = sorted(((i,j,k) for i in range(6) for j in range(8) for k in range(8)),
                            key=lambda m: (sum(m),m))
        self.index = {m:i for i,m in enumerate(self.basis)}
        self.degrees = [2*sum(m) for m in self.basis]
    def apply(self,n,value):
        if n == 0:
            return value
        if n < 0 or n % 2:
            return 0
        out = 0
        while value:
            bit = value & -value
            value ^= bit
            m = self.basis[bit.bit_length()-1]
            for w in twist:
                left = n//2 - sum(w)
                if left < 0:
                    continue
                for a in range(left+1):
                    for b in range(left-a+1):
                        d = (a,b,left-a-b)
                        if all(r<=s and comb(s,r)%2 for s,r in zip(m,d)):
                            target = tuple(i+j+k for i,j,k in zip(m,d,w))
                            if target in self.index:
                                out ^= 1 << self.index[target]
        return out

def load_module(name,path):
    spec = importlib.util.spec_from_file_location(name,path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name]=mod
    spec.loader.exec_module(mod)
    return mod

def main():
    global core, driver, thom, module, P0, P1, generators
    here = Path(__file__).resolve().parent
    # Only the definitions are evaluated, avoiding side effects of the
    # unrelated historical driver.
    from types import SimpleNamespace
    core = load_module("cp7_reconstructed_core",here/"c7_a2_minimal_resolution.py")
    core.configure_algebra("full",14)
    tree=ast.parse((here/"m3_absolute_adams_e2.py").read_text())
    ns={"core":core}
    nodes=[n for n in tree.body if isinstance(n,(ast.ClassDef,ast.FunctionDef)) and n.name in
           {"AdaptedModule","verify_map","map_profile"}]
    exec(compile(ast.Module(body=nodes,type_ignores=[]),str(here/"m3_absolute_adams_e2.py"),"exec"),ns)
    driver=SimpleNamespace(**{k:ns[k] for k in ("AdaptedModule","verify_map","map_profile")})
    thom=ThreeVariableThom()
    module=driver.AdaptedModule(thom,14)
    P0,P1=core.resolution(module,1,14,"reconstructed CP7")
    generators=[j for j,(d,_) in enumerate(P1.gens) if d==14]
    assert module.dim==116 and generators==[50,51,52,53]
    rows=[]
    historical=[]
    for j in generators:
        terms=[]
        diff=[]
        for k in core.bits(P1.gens[j][1]):
            g,a=P0.names[k]
            degree,support=P0.gens[g]
            op=list(core.MON[a])
            poly=[list(thom.basis[module.keep[i]]) for i in core.bits(support)]
            terms.append({"generator_index":g,"generator_degree":degree,
                          "generator_polynomial":poly,"operation_Milnor":op})
            diff.append([g,op])
        rows.append({"index":j,"differential":terms})
        historical.append({"filtration":1,"internal_degree":14,"index":j,"differential":diff})
    saved=json.loads((here/"CP7_HIGHER_FILTRATION_EXT_FRONTIER.json").read_text())
    assert historical==[r for r in saved["stem13_generators"] if r["filtration"]==1]
    result={"scope":"Reconstructed from the stated Thom twist and exact minimal resolution; not the original historical bytes.",
            "module_dimension":module.dim,"P1_degree14_differentials":rows}
    out=here/"CP7_FIRST_RELATION_GENERATORS_EXTRACTED.json"
    out.write_text(json.dumps(result,indent=2)+"\n")
    print("All four degree-14 differentials agree term-for-term with the retained certificate.")

# The old Hopf-product consumer imports this module directly.
if __name__ == "__main__" or __name__ == "conditional_transfer":
    main()

