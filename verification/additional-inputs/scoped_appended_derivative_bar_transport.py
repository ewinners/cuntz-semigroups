#!/usr/bin/env python3
"""Recover the exact a=96 coefficient-derivative transport of a frozen bar chain.

No new large Thom module or constraint system is constructed. The proof uses
its exact low-inner-square bound and the Frobenius twist identity.
"""
from pathlib import Path
import json,hashlib,math
ROOT=Path(__file__).resolve().parents[2]
DIR=Path(__file__).resolve().parent
oldp=DIR/'NORMALIZED_BAR_CHAIN_4_10_ENLARGED_PRIMARY.json'
diffp=DIR/'NORMALIZED_BAR_DIFFERENCE_4_18_VERSUS_4_10.json'
assert hashlib.sha256(oldp.read_bytes()).hexdigest()=='d7837efe7d05e2df8bc15f7c074fb9dfe772756c0f67114a935e6aaefc4322b6'
assert hashlib.sha256(diffp.read_bytes()).hexdigest()=='912745e16765a078690600e5832c2923281b3e6a8af378a7e6f659d1bc9c9417'
old=json.loads(oldp.read_text());diff=json.loads(diffp.read_text())

def toggle(s,q):
 if q in s:s.remove(q)
 else:s.add(q)
C=set()
for q in diff['difference_two_chain_by_square_pair']:
 for v in q['coefficient_monomials']:toggle(C,(q['outer_Sq'],q['inner_Sq'],tuple(v)))
for q in old['bar_two_chain']:
 for c in(2,3):
  v=list(q['monomial']);v[c]+=8
  toggle(C,(q['outer_Sq'],q['inner_Sq'],tuple(v)))
assert len(C)==4126
assert max(b for a,b,v in C)==24
new=set()
for a,b,(x,y,z,t)in C:
 if y%2:toggle(new,(a,b,(x,y-1,z,97,t)))
# Recover R18 from the exact frozen functional's literal positive-square relation.
src=DIR/'SURFACE_ADEM_EXTENSION_4_18_EXTRA_1.json'
r=json.loads(src.read_text());TR=set()
for q in r['characters']['primary_y1']['terms']:
 x,y,z,t=q['monomial']
 if y%2:toggle(TR,(q['Sq'],(x,y-1,z,97,t)))
assert all(a+b+sum(v)==122 and b<32 for a,b,v in new)
assert all(n+sum(v)==122 for n,v in TR)
assert all(v[1]%2==0 for a,b,v in new)
# Exact negative-binomial check for the only possible added low coefficient.
low=[((-1)**j*math.comb(96+j-1,j))%2 for j in range(32)]
assert low==[1]+[0]*31
report={'scope':__doc__,'source_weights':[4,18],'appended_weight':96,'new_weights':[4,18,96],
 'enlarged_factor_one_based':1,'coefficient_map':'w^97 partial_y, degree96',
 'old_degree':26,'new_degree':122,'source_chain_terms':len(C),'transported_chain_terms':len(new),
 'max_inner_square':max(b for a,b,v in C),'intertwining_bound':32,
 'extra_effective_twist':'((1+w+t)/(1+w))^96',
 'effective_twist_has_no_positive_terms_below_32':True,
 'negative_binomial_coefficients_of_(1+w)^-96_through_31':low,
 'literal_boundary_identity':'d(T C18) = T R18 by the proved low-inner intertwining lemma',
 'no_actual_new_primary_equality_claim':True,
 'transported_bar_two_chain':[{'outer_Sq':a,'inner_Sq':b,'monomial':v}for a,b,v in sorted(new)],
 'transported_bar_one_cycle':[{'Sq':n,'monomial':v}for n,v in sorted(TR)],
 'top_Sq1_actual_new_primary_monomial':[2,5,18,96,0],
 'top_Sq1_transported_cycle_monomial':[2,4,18,97,0],
 'different_literal_cycles':True,
 'derivative_guard':'partial_y T R18 =0; partial_y R_y,new is the adjacent genuine Wu cycle of degree121',
 'dependencies':[{'path':str(p.relative_to(ROOT)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}for p in(oldp,diffp,src,Path(__file__))]}
out=ROOT/'build/auxiliary/SCOPED_APPENDED_96_DERIVATIVE_BAR_TRANSPORT.json'
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'path':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
 'transported_chain_terms':len(new),'transported_cycle_terms':len(TR),'max_inner':24,'bound':32},indent=2))
