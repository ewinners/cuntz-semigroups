#!/usr/bin/env python3
"""One exact witness that an order-eight mixed selector survives I124.

No rank search. Produce one ordinary A(2)-socle polynomial, its Frobenius
functional, and check that functional against every incoming 1/2/4 column
using a separate signed-binomial expansion of the specified old Wu factor.
"""
from itertools import product
from math import comb
from pathlib import Path
import hashlib
import json
import time

HERE = Path(__file__).resolve().parent
CAP = (6, 9, 37, 1000)
ZERO = (0, 0, 0, 0)

def toggle(s, x):
    if x in s:
        s.remove(x)
    else:
        s.add(x)

def plus(a, b):
    return tuple(x+y for x, y in zip(a, b))

def allowed(a):
    return all(0 <= x < c for x, c in zip(a, CAP))

def choose(n, k):
    if k < 0:
        return 0
    if n >= 0:
        return (comb(n, k) & 1) if k <= n else 0
    return comb(k-n-1, k) & 1

def sq(n, polynomial):
    out = set()
    for a in polynomial:
        for inc in product(*(range(min(n,x)+1) for x in a)):
            if sum(inc) != n or not all(choose(x,j) for x,j in zip(a,inc)):
                continue
            b = plus(a, inc)
            if allowed(b):
                toggle(out, b)
    return out

def milnor(source, goal=(7,3,1)):
    # psi(x)=x+x^2 xi1+x^4 xi2+x^8 xi3. Expand each exponent by
    # binary Frobenius before selecting the specified Milnor coefficient.
    states = {(ZERO, (0,0,0))}
    for axis, exponent in enumerate(source):
        for bit in range(exponent.bit_length()):
            b = 1 << bit
            if not (exponent & b):
                continue
            nxt = set()
            for a, r in states:
                for j in range(4):
                    aa, rr = list(a), list(r)
                    aa[axis] += b << j
                    if j:
                        rr[j-1] += b
                    if allowed(aa) and all(x <= y for x,y in zip(rr,goal)):
                        toggle(nxt, (tuple(aa),tuple(rr)))
            states = nxt
    return {a for a,r in states if r == goal}

def linear_power(axes, n):
    p = {ZERO}
    for _ in range(n):
        q = set()
        for a in p:
            for axis in axes:
                b = list(a); b[axis] += 1; b = tuple(b)
                if allowed(b):
                    toggle(q, b)
        p = q
    return p

def wu_through4():
    factors = [((0,),-6),((1,),-9),((2,),-37),((3,),-167),
               ((2,3),6),((1,2,3),1)]
    p = {ZERO}
    for axes, exponent in factors:
        f = set()
        for n in range(5):
            if choose(exponent,n):
                f.symmetric_difference_update(linear_power(axes,n))
        q = set()
        for a in p:
            for b in f:
                c = plus(a,b)
                if sum(c) <= 4 and allowed(c):
                    toggle(q,c)
        p = q
    return [set(a for a in p if sum(a)==n) for n in range(5)], factors

def twisted_square(n,a,W):
    out = set()
    for inc in product(*(range(min(n,x)+1) for x in a)):
        k = sum(inc)
        if k > n or not all(choose(x,j) for x,j in zip(a,inc)):
            continue
        for g in W[n-k]:
            b = plus(plus(a,inc),g)
            if allowed(b):
                toggle(out,b)
    return out

def basis(d):
    for x in range(6):
        for y in range(9):
            for z in range(37):
                w=d-x-y-z
                if w >= 0:
                    yield (x,y,z,w)

def main():
    started=time.time()
    h=milnor((3,3,7,19))
    assert h and all(sum(a)==55 for a in h)
    low={n:sq(n,h) for n in (1,2,4)}
    assert all(not s for s in low.values())
    g={plus(a,(0,0,0,72)) for a in h}
    assert all(sum(a)==127 for a in g)
    selector=(2,4,2,0) # x^2 y^4 z^2, the exact degree8 numerator selector
    eg={plus(a,selector) for a in g if allowed(plus(a,selector))}
    assert eg
    # Compute Lambda_R(f*g) by the literal original-C coefficient
    # Lambda_C(rho*a*f*g), avoiding any implementation of monic reduction.
    rho_a=set()
    for c in linear_power((2,3),6):
        for axis in (1,2,3):
            b=list(plus(c,(0,1,0,26)));b[axis]+=1
            toggle(rho_a,tuple(b))
    top=(5,9,36,192)
    dual=set()
    for a in g:
        for b in rho_a:
            m=tuple(t-x-y for t,x,y in zip(top,a,b))
            if allowed(m) and sum(m)==81:
                toggle(dual,m)
    assert dual
    sources=[]
    for m in sorted(dual):
        f=tuple(x-y for x,y in zip(m,selector))
        if allowed(f) and sum(f)==73:
            sources.append(f)
    assert sources
    f=sources[0]
    target=plus(f,selector)
    assert target in dual
    W,factors=wu_through4()
    counts={}
    for n in (1,2,4):
        count=0
        for a in basis(81-n):
            image=twisted_square(n,a,W)
            assert len(image & dual)%2 == 0, (n,a)
            count+=1
        counts[str(n)]=count
    obj={"schema":"gp-one-e8-selector-survives-i124-v1",
         "acceptedByThisVerifier":True,"halfDegree":81,
         "milnorInput":[3,3,7,19],"milnorCoefficient":[7,3,1],
         "ordinarySocleDegree55":list(map(list,sorted(h))),
         "ordinarySocleTerms":len(h),"ordinarySquaresChecked":[1,2,4],
         "periodicMultiplier":[0,0,0,72],
         "selector":list(selector),"selectorTimesSocleTerms":len(eg),
         "dualTargetMonomials":list(map(list,sorted(dual))),
         "dualTerms":len(dual),"positivePairingSource":list(f),
         "positivePairingTarget":list(target),"targetPairing":1,
         "allIncomingColumnCounts":counts,"allIncomingColumnsChecked":sum(counts.values()),
         "originalWuFactors":[[list(a),e] for a,e in factors],
         "oldMonicRelationInactiveInDirectChecks":True,
         "fullPhysicalE8SelectorMatrixComputed":False,
         "scope":"The multiplication x^2*y^4*z^2 has a nonzero image modulo imSq_B1+imSq_B2+imSq_B4 in qa degree81. It does not prove that a particular physical E8 gauge has a nonzero coefficient on this selector.",
         "verifierSha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         "seconds":time.time()-started}
    dest=HERE/'E8_SELECTOR_NONZERO_I124_EXACT_CERTIFICATE.json'
    assert not dest.exists()
    dest.write_text(json.dumps(obj,sort_keys=True,indent=2)+'\n')
    print(json.dumps({"path":str(dest),"sha256":hashlib.sha256(dest.read_bytes()).hexdigest(),
                      "socleTerms":len(h),"dualTerms":len(dual),"source":f,
                      "target":target,"columns":sum(counts.values()),"seconds":obj['seconds']}))

if __name__=='__main__':main()
