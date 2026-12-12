#!/usr/bin/env python3
"""Exact actual-bar certificates for the literal low-relation monomial test.

The only supplied geometric input is the audited low action of the old
physical module. This checker uses its separated binomial form and expands
all actual Adem multiplication faces; no quotient or bar solver is imported.
"""
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path
import gzip
import hashlib
import json

HERE = Path(__file__).resolve().parent
CAPS = (5,9,36,192,722,122)
SHIFTS = (0,2,1,3,0)


def C(n,k):
    if k<0:
        return 0
    if n>=0:
        return comb(n,k) % 2 if k<=n else 0
    return comb(k-n-1,k) % 2


def toggle(s,v):
    if v in s:
        s.remove(v)
    else:
        s.add(v)


@lru_cache(None)
def normalize(w):
    w=tuple(i for i in w if i)
    for p in range(len(w)-1):
        a,b=w[p:p+2]
        if a<2*b:
            out=set()
            for j in range(a//2+1):
                if C(b-j-1,a-2*j):
                    tail=(a+b-j,j) if j else (a+b,)
                    out.symmetric_difference_update(normalize(w[:p]+tail+w[p+2:]))
            return frozenset(out)
    return frozenset([w])


@lru_cache(None)
def square(real_index,m,recipient=True):
    if real_index % 2:
        return frozenset()
    r=real_index//2
    assert r<=2
    if not r:
        return frozenset([m])
    shifts=SHIFTS+((-1 if recipient else 0),)
    increments=[]
    for i in range(6):
        e=[0]*6;e[i]=r
        increments.append(tuple(e))
    if r==2:
        for i in range(6):
            for j in range(i+1,6):
                e=[0]*6;e[i]=e[j]=1
                increments.append(tuple(e))
    ans=set()
    for inc in increments:
        coeff=1
        for e,s,k in zip(m,shifts,inc):
            coeff *= C(e+s,k)
        out=tuple(e+k for e,k in zip(m,inc))
        if coeff and all(e<=cap for e,cap in zip(out,CAPS)):
            toggle(ans,out)
    return frozenset(ans)


def op(real_index,poly,recipient=True):
    ans=set()
    for m in poly:
        ans.symmetric_difference_update(square(real_index,m,recipient))
    return ans


def h(poly):
    ans=set()
    for m in poly:
        if m[3]%2:
            y=list(m);y[3]-=1
            toggle(ans,tuple(y))
    return ans


def bar(chain,left,right,coefficients):
    for m in coefficients:
        toggle(chain,((left,),(right,),m))


def boundary(chain):
    out=set()
    for a,b,m in chain:
        for w in normalize(a+b):
            toggle(out,(w,m))
        assert len(b)==1
        for coeff in square(b[0],m):
            toggle(out,(a,coeff))
    return out


def primitive(x):
    # If m=Sq4 x and Sq4 m=0, the three terms are C_nu(x),
    # the Adem correction for Sq6(Sq2 x), and C_eta(h Sq4 Sq2 x).
    ax=op(2,{x});m=op(4,{x});u=op(4,ax)
    assert not op(4,m)
    assert not op(2,u)
    assert op(2,h(u))==u
    chain=set()
    bar(chain,4,4,{x});bar(chain,6,2,{x});bar(chain,7,1,{x})
    bar(chain,2,4,ax);bar(chain,5,1,ax)
    bar(chain,2,2,h(u));bar(chain,3,1,h(u))
    assert boundary(chain)=={((4,),a) for a in m}
    return chain,m


def main():
    closed=[]
    for x,y,z,w in product((0,4,5),(2,6,8,9),tuple(range(3,36,4))+(36,),range(1,119,4)):
        t=118-x-y-z-w
        if t>=0 and t%4==0:
            c=(x,y,z,w,t,0)
            assert not square(2,c,False) and not square(4,c,False)
            closed.append(c)
    assert len(closed)==1117
    records=[]
    for c in closed:
        d=list(c)
        if c[3]>=5:
            lowered='w';d[3]-=2
        else:
            assert c[4]>=4
            lowered='t';d[4]-=2
        d=tuple(d)
        assert not square(2,d,False)
        assert square(4,d,False)=={c}
        for family in ('delta_M','delta_Q'):
            coeff=list(d)
            if family=='delta_M':
                coeff[5]=2
                target=list(c);target[5]=2
            else:
                coeff[4]+=1;coeff[5]=1
                target=list(c);target[4]+=1;target[5]=1
            coeff,target=tuple(coeff),tuple(target)
            chain,m=primitive(coeff)
            assert m=={target}
            assert all(sum(a)+sum(b)+2*sum(p)==244 for a,b,p in chain)
            assert all(C(1200,p[5])==0 for _,_,p in chain)
            assert all(p[4]<=122 for _,_,p in chain)
            records.append({'family':family,'old_coefficient_c':c,'lowered_variable':lowered,
                            'old_preimage_d':d,'actual_target':[[[4],target]],
                            'actual_positive_two_chain':sorted(chain),
                            'boundary_residual_terms':0})
    payload=json.dumps({'schema':'gp-nu-square-monomial-certificates-v1','records':records},separators=(',',':')).encode()
    artifact=HERE/'NU_SQUARE_MONOMIAL_REDUNDANCY_CERTIFICATES.json.gz'
    artifact.write_bytes(gzip.compress(payload,mtime=0))
    receipt={
        'schema':'gp-nu-square-monomial-redundancy-v1',
        'variable_order':['x','y','z','w','t','v'],
        'old_coefficient_half_degree':118,
        'old_monomials_annihilated_by_actual_Sq2_and_Sq4':len(closed),
        'target_actual_internal_degree':244,
        'actual_target_cycles':len(records),
        'full_actual_boundary_residual_terms':0,
        'every_primitive_coefficient_in_recipient_selector_kernel':True,
        'bounded_auxiliary_CP122_cap_retained':True,
        'bar_lengths':sorted({len(r['actual_positive_two_chain']) for r in records}),
        'certificate_sha256':hashlib.sha256(artifact.read_bytes()).hexdigest(),
        'uncompressed_payload_sha256':hashlib.sha256(payload).hexdigest(),
        'verifier_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'all_checks_passed':True,
        'scope':'Every displayed monomial nu-square test is already a full Steenrod boundary; no assertion about arbitrary coefficient combinations or the whole connecting images.'
    }
    (HERE/'NU_SQUARE_MONOMIAL_REDUNDANCY_RECEIPT.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2))


if __name__=='__main__':
    main()
