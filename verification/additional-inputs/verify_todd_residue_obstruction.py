#!/usr/bin/env python3
"""Exact arithmetic certificate for the scoped stable-J residue obstruction.

The topology input is the cited Atiyah--Todd/Adams--Walker order theorem;
this script verifies its numerical application and the separate mod-two
coefficient equalities. It does not compute actual spherical maps.
"""
import hashlib
import json
import math
from pathlib import Path

def nu2(n):
    n=abs(n)
    if not n: raise ValueError('valuation of zero not used')
    r=0
    while n%2==0:
        n//=2
        r+=1
    return r

def todd_2(d):
    if d==0: return 0
    return max(j+nu2(j) for j in range(1,d+1))

def order_exp(c,d): return max(0,todd_2(d)-nu2(c))

def first_detecting(c):
    for d in range(1,512):
        if order_exp(c,d): return d
    raise AssertionError('range exhausted')

def parity_choose(n,k):
    return math.comb(n,k)&1 if 0<=k<=n else 0

N=122
comparisons=[]
for n0 in (48,304):
    selectors=[]
    for j in range(N+1):
        a=parity_choose(1200,j);b=parity_choose(n0,j)
        assert a==b
        if a: selectors.append(j)
    numerator_checks=0
    for i in range(N+1):
        for j in range(N+1):
            q=i+j
            a=parity_choose(1200,q)*parity_choose(q,i)
            b=parity_choose(n0,q)*parity_choose(q,i)
            assert a==b,(n0,i,j,a,b)
            numerator_checks+=1
    # [v^i](1+v)^(-n-1)=(-1)^i binom(n+i,i).
    for i in range(N+1):
        assert (math.comb(1200+i,i)&1)==(math.comb(n0+i,i)&1)
    delta=1200-n0
    comparisons.append({'n':1200,'comparison_n':n0,'difference':delta,
        'difference_v2':nu2(delta),'bounded_selector_support':selectors,
        'selector_coefficients_verified':N+1,
        'bounded_numerator_coefficients_verified':numerator_checks,
        'bounded_denominator_coefficients_verified':N+1,
        'difference_J_order_exp_CP122':order_exp(delta,N),
        'first_nonzero_projective_dimension_2local':first_detecting(delta),
        'difference_J_order_exp_CP8':order_exp(delta,8)})

a=todd_2(N)
assert a==123
assert [j for j in range(1,N+1) if j+nu2(j)==a]==[120,122]
assert order_exp(1200,N)==119
assert first_detecting(1200)==4
assert order_exp(1200,4)==2
assert first_detecting(1152)==8
assert order_exp(1152,8)==4
assert order_exp(1152,7)==0
report={'schema':'gp-todd-residue-obstruction-v1','N':N,
    'external_theorem':'ord_2 J_R(K-1 on CP^d) = 2^max_{1<=j<=d}(j+nu_2(j))',
    'todd2_exponent_CP122':a,'maximizing_j':[120,122],
    'literal_n_v2':nu2(1200),'literal_J_order_exp_CP122':order_exp(1200,N),
    'literal_first_detecting_dimension':first_detecting(1200),
    'literal_J_order_exp_CP4':order_exp(1200,4),
    'comparisons':comparisons,
    'small_dimension_todd_exponents':[{'d':d,'exponent':todd_2(d)} for d in range(13)],
    'all_arithmetic_checks_passed':True,
    'scope':'Excludes base-preserving spherical twist equivalence; does not prove nonzero primary or exclude arbitrary unparameterized cofiber equivalence.',
    'verifier_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
out=Path(__file__).with_name('TODD_RESIDUE_OBSTRUCTION_RECEIPT.json')
out.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
