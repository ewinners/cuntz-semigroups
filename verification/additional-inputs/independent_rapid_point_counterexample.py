"""Complete actual-Adem first-extension countercalibration for rapid point append.

The old N=3 point primary has a literal positive boundary. Its even rapid append
b=4>N has a nonzero full first-extension value. No primitive-only quotient is used.
"""
from pathlib import Path
from functools import lru_cache
from math import comb
import hashlib
import json

OUT = Path(__file__).resolve().parent


def pc(n, k):
    if k < 0:
        return 0
    return (comb(k-n-1, k) & 1) if n < 0 else ((comb(n, k) & 1) if k <= n else 0)


def toggle(s, v):
    if v in s:
        s.remove(v)
    else:
        s.add(v)


class Model:
    def __init__(self, m):
        self.m = m
        self.D = m+3
        self.caps = (6, 2*m+1, self.D+1)
        self.num = {(0, 0, 0)}
        choices = [((0, 0, 0), (2, 0, 0), (0, 0, 2))]
        bit = 1
        while bit <= m:
            if bit & m:
                choices.append(((0, 0, 0), (0, bit, 0), (0, 0, bit)))
            bit *= 2
        for options in choices:
            nxt = set()
            for a in self.num:
                for b in options:
                    toggle(nxt, tuple(x+y for x, y in zip(a,b)))
            self.num = nxt

    @lru_cache(None)
    def basis(self, d):
        return tuple((i,j,d-i-j) for i in range(min(5,d)+1)
                     for j in range(min(2*self.m,d-i)+1)
                     if d-i-j < self.caps[2]) if d >= 0 else ()

    @lru_cache(None)
    def sq(self, n, v):
        if n == 0:
            return frozenset((v,))
        i,j,e = v
        ans = set()
        for dx,dw,dt in self.num:
            rem = n-dx-dw-dt
            if rem < 0 or i+dx >= 6 or j+dw >= self.caps[1]:
                continue
            for a in range(min(rem,5-i-dx)+1):
                if not pc(i-6,a):
                    continue
                for b in range(min(rem-a,self.caps[1]-1-j-dw)+1):
                    c = rem-a-b
                    if e+dt+c < self.caps[2] and pc(j-2*self.m-1,b) and pc(e,c):
                        toggle(ans,(i+dx+a,j+dw+b,e+dt+c))
        return frozenset(ans)

    def primary(self):
        return {(self.D-i-j,i,j,0) for i in (0,2) for j in range(self.m+1)
                if pc(2*self.m-j,j)}


def pair(a,b):
    if a >= 2*b:
        return {(a,b)}
    return {(a+b-j,j) if j else (a+b,)
            for j in range(a//2+1) if pc(b-j-1,a-2*j)}


def d2(model, chain, actual=False):
    result = set()
    for a,b,i,j,e in chain:
        v = (i,j,e)
        for w in pair(a,b):
            toggle(result,(w,v))
        if not actual or b%2==0:
            for u in model.sq(b//2 if actual else b,v):
                toggle(result,((a,),u))
    return result


def main():
    old = Model(0)
    old_chain = {(1,2,0,0,0),(1,1,1,0,0),(1,1,0,0,1)}
    actual_old = set()
    for a,b,*v in old_chain:
        toggle(actual_old,(2*a,2*b,*v))
        for j in range((a-1)//2+1):
            if a < 2*b and pc(b-j-1,a-2*j-1):
                toggle(actual_old,(2*a+2*b-2*j-1,2*j+1,*v))
    assert d2(old,old_chain)=={((a,),(i,j,e)) for a,i,j,e in old.primary()}
    assert d2(old,actual_old,True)=={((2*a,),(i,j,e)) for a,i,j,e in old.primary()}
    new = Model(4)
    D = new.D
    coords = [(n,*v) for n in range(1,D+1) for v in new.basis(D-n)]
    lookup = {v:i for i,v in enumerate(coords)}
    rows = []
    row_sources = []
    for a in range(1,D):
        for b in range(1,D-a+1):
            if a >= 2*b:
                continue
            for v in new.basis(D-a-b):
                row = 0
                for target in new.sq(b,v):
                    row ^= 1 << lookup[(a,*target)]
                for j in range(a//2+1):
                    if pc(b-j-1,a-2*j):
                        for target in new.sq(j,v):
                            row ^= 1 << lookup[(a+b-j,*target)]
                rows.append(row)
                row_sources.append((a,b,*v))
    pivots = {}
    for row in rows:
        v = row
        while v:
            p = v.bit_length()-1
            if p not in pivots:
                pivots[p] = v
                break
            v ^= pivots[p]
    target = 0
    for x in new.primary():
        target ^= 1 << lookup[x]
    rem = target
    for p in sorted(pivots,reverse=True):
        if (rem >> p) & 1:
            rem ^= pivots[p]
    assert rem, "Expected full first-extension counterexample not found"
    free = (rem & -rem).bit_length()-1
    dual = 1 << free
    for p in sorted(pivots):
        if ((pivots[p] & dual).bit_count() & 1):
            dual ^= 1 << p
    assert all((r&dual).bit_count()%2==0 for r in rows)
    assert (target&dual).bit_count()%2==1
    support = [c for i,c in enumerate(coords) if (dual>>i)&1]
    support_set = set(support)
    def phi_actual(a,v):
        return int(a>0 and a%2==0 and (a//2,*v) in support_set)
    actual_rows = 0
    for a in range(1,2*D):
        for b in range(1,2*D-a+1):
            if a>=2*b or (a+b)%2:
                continue
            for v in new.basis(D-(a+b)//2):
                value = 0
                if b%2==0:
                    for u in new.sq(b//2,v):
                        value ^= phi_actual(a,u)
                for j in range(a//2+1):
                    if j%2==0 and pc(b-j-1,a-2*j):
                        for u in new.sq(j//2,v):
                            value ^= phi_actual(a+b-j,u)
                assert value==0,(a,b,v)
                actual_rows += 1
    dprimary = set()
    for a,*v in new.primary():
        dprimary.symmetric_difference_update(new.sq(a,tuple(v)))
    assert not dprimary
    artifact = {"schema":"gp-exact-rapid-point-append-counterexample-v1",
                "old_half_degree":3,"append_b":4,"b_greater_than_N":True,
                "new_half_degree":D,"old_half_primary":sorted(old.primary()),
                "old_half_positive_two_chain":sorted(old_chain),
                "old_actual_positive_two_chain":sorted(actual_old),
                "new_primary_half":sorted(new.primary()),
                "new_full_first_extension_support_half":support,
                "new_full_first_extension_support_actual":[(2*a,*v) for a,*v in support],
                "all_single_square_coordinates":coords,
                "complete_half_Adem_relation_sources":row_sources,
                "complete_half_Adem_relation_rows_hex":[hex(r) for r in rows],
                "coordinate_count":len(coords),"relation_count":len(rows),
                "relation_rank":len(pivots),"dual_support_count":len(support),
                "all_actual_Adem_extension_checks":actual_rows,
                "primary_dual_pairing":1,"primary_module_boundary":0,
                "old_actual_boundary_verified":True,
                "scope":"Refutes general point propagation from old Tor1 zero and even b>N. Does not refute an even-N enlarged-surface hypothesis or b>=2N. Formal primary nonzero does not imply a geometric primary-one sphere, and is compatible with the independently known D(4)=8 via an Adams differential."}
    text = json.dumps(artifact,indent=2)
    path = OUT/"EXACT_RAPID_POINT_APPEND_COUNTEREXAMPLE.json"
    path.write_text(text)
    print(json.dumps({k:v for k,v in artifact.items() if k not in
                     ("all_single_square_coordinates","complete_half_Adem_relation_sources",
                      "complete_half_Adem_relation_rows_hex")}))
    print(json.dumps({"file":str(path),"sha256":hashlib.sha256(text.encode()).hexdigest(),
                      "verifier_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}))


if __name__=="__main__":
    main()
