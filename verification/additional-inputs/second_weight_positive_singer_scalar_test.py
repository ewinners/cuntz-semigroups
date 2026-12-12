#!/usr/bin/env python3
"""One direct positive-chain test of the already computed (4,18) module.

No module elimination, resolution, or new-weight probe is performed. Tests only
(c1^4+(z+t)^8) times the frozen positive (4,10) primitive.
"""
from pathlib import Path
import sys,json,hashlib,time,math
from collections import defaultdict
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
sys.path.insert(0,str(HERE))
from surface_first_extension_adem_constraints import SurfaceThomModule
from first_extension_adem_constraints import bits
DIR=Path(__file__).resolve().parent
p=DIR/'POSITIVE_SINGER_TWO_CHAIN_4_10_ENLARGED_PRIMARY.json'
assert hashlib.sha256(p.read_bytes()).hexdigest()=='93c2801ae522725f569ae0e2611c9aa94ec33bc32001e6c7d01a4a2c753c10c5'
old=json.loads(p.read_text());source=DIR/'SURFACE_ADEM_EXTENSION_4_18_EXTRA_1.json'
assert hashlib.sha256(source.read_bytes()).hexdigest()=='0182dca6ebcb42b7a74a662ad19e5b63107a6fe6c3f38f8ae834b4165e8bc926'
raw=json.loads(source.read_text());M=SurfaceThomModule((4,18),0);start=time.monotonic()

def toggle(s,x):
 if x in s:s.remove(x)
 else:s.add(x)

C=set();CH=set();CQ=set()
for q in old['Gamma2_terms']:
 a,b=q['c0_exponent'],q['c1_exponent'];v=tuple(q['monomial'])
 toggle(CQ,(a,b+4,M.index[v]))
 for coord in(2,3):
  w=list(v);w[coord]+=8;w=tuple(w)
  if w in M.index:toggle(CH,(a,b,M.index[w]))
C=CQ^CH

def boundary(chain):
 out=set()
 for a,b,j in chain:
  assert b>=0 and 2*a+b>=0
  assert 3*a+2*b+M.degrees[j]+2==26
  # Lucas: precisely the bit-submasks of b contribute.
  t=b
  while True:
   sq=a+t+1;u=2*a+2*b-t
   assert u>=0
   if sq>=0:
    for k in bits(M.square_column(sq,j)):toggle(out,(u,k))
   if t==0:break
   t=(t-1)&b
 return out
BQ=boundary(CQ);BH=boundary(CH);BC=BQ^BH
expected={(q['Sq']-1,M.index[tuple(q['monomial'])])for q in raw['characters']['primary_y1']['terms']}
# Verify the baseline multiplication is exactly the known literal chain transport.
expected_H=set()
base=json.loads((DIR/'NORMALIZED_BAR_CHAIN_4_10_ENLARGED_PRIMARY.json').read_text())
for q in base['bar_one_cycle']:
 for coord in(2,3):
  w=list(q['monomial']);w[coord]+=8;w=tuple(w)
  if w in M.index:toggle(expected_H,(q['Sq']-1,M.index[w]))
assert BH==expected_H
residual=BC^expected
image=0
for u,j in residual:image^=M.square_column(u+1,j)
assert not image
by=defaultdict(list)
for u,j in sorted(residual):by[u].append(M.basis[j])
report={'scope':__doc__,'multiplier':'c1^4 + (z+t)^8','old_degree':18,'new_degree':26,
 'all_multiplier_terms_positive':True,'candidate_Gamma2_terms':len(C),
 'H8_part_matches_accepted_literal_transport':True,'candidate_boundary_terms':len(BC),
 'actual_primary_terms':len(expected),'candidate_is_primary_primitive':not residual,
 'residual_is_cycle':True,'residual_terms':len(residual),
 'residual_by_u_exponent':[{'u_exponent':u,'coefficient_monomials':v}for u,v in sorted(by.items())],
 'dependencies':[{'path':str(q.relative_to(ROOT)),'sha256':hashlib.sha256(q.read_bytes()).hexdigest()}for q in(p,source,Path(__file__),HERE/'surface_first_extension_adem_constraints.py')],
 'elapsed_seconds':time.monotonic()-start}
out=ROOT/'build/auxiliary/SECOND_WEIGHT_DIRECT_POSITIVE_SINGER_MULTIPLIER_TEST.json'
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'path':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
 'candidate_is_primitive':not residual,'residual_terms':len(residual),'u_exponents':sorted(by),
 'residual_u0':by.get(0,[]),'elapsed_seconds':report['elapsed_seconds']},indent=2))
