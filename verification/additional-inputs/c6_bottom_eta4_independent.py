"""Independent exact cobar verification of the six-term C6 certificate.

Uses the separately written full-Cu coproduct engine, with independently
rebuilt CP17/CP7 coaction and basis.  The conclusion is an E2 nonboundary;
homotopy survival requires the separately stated Adams argument.
"""
from functools import lru_cache
import json
from pathlib import Path
import cp_bottom_h3_square as E

@lru_cache(None)
def cp_coact(j):
    out={(j,E.ZERO)}
    factor={(1,E.ZERO)}
    for i in range(1,5):
        m=[0]*4;m[i-1]=2
        factor.add((2**i,tuple(m)))
    for k in range(8,j):
        poly={(0,E.ZERO)}
        for _ in range(k):
            poly=E.poly_mul(poly,factor,j)
        for power,monomial in poly:
            if power==j:
                out.add((k,monomial))
    return frozenset(out)

E.coact=cp_coact

def words(degree,length):
    if length==0:
        if degree==0: yield ()
        return
    for n in range(1,degree+1):
        for m in E.mons(n):
            for rest in words(degree-n,length-1):
                yield (m,)+rest

def basis(length):
    return [(j,w) for j in range(8,18)
            for w in words(34-2*j,length)]

certificate={
 (8,((2,0,0,0),(16,0,0,0))),
 (8,((14,0,0,0),(4,0,0,0))),
 (8,((15,0,0,0),(3,0,0,0))),
 (8,((16,0,0,0),(2,0,0,0))),
 (15,((1,0,0,0),(3,0,0,0))),
 (15,((2,0,0,0),(2,0,0,0))),
}
target=(8,((2,0,0,0),(16,0,0,0)))
c1,c2=basis(1),basis(2)
index={x:i for i,x in enumerate(c2)}
assert certificate<=set(c2)
assert not E.differential(*target)
assert target in certificate
pivots={}
used_rows=set()
for x in c1:
    dx=E.differential(*x)
    used_rows.update(dx)
    assert len(dx & certificate)%2==0
    dd=set()
    for y in dx:
        for z in E.differential(*y): E.toggle(dd,z)
    assert not dd
    col=sum(1<<index[y] for y in dx)
    while col:
        p=col.bit_length()-1
        if p in pivots: col^=pivots[p]
        else:
            pivots[p]=col
            break
residue=1<<index[target]
while residue and residue.bit_length()-1 in pivots:
    residue^=pivots[residue.bit_length()-1]
result={
 "scope":"Independent full-A E2 verification; no standalone homotopy claim",
 "bottom":8,"top":17,"desuspended_internal_degree":18,
 "C1_dimension":len(c1),"C2_dimension":len(c2),
 "used_C2_rows":len(used_rows),
 "boundary_rank":len(pivots),"six_term_dual_annihilates_all_boundaries":True,
 "target_cycle":True,"dual_on_target":1,"target_is_boundary":residue==0,
}
assert result["C1_dimension"]==59
assert result["boundary_rank"]==56
assert not result["target_is_boundary"]
output=Path(__file__).with_name("c6_bottom_eta4_independent_results.json")
output.write_text(json.dumps(result,indent=2)+"\n")
print(json.dumps(result,indent=2))
