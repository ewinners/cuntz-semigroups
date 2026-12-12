#!/usr/bin/env python3
"""Reconstruct two frozen bar chains and verify their eight-step difference.

Reads existing certificates only. No extension constraint matrix or new weight
probe is computed. The bar boundary is independently checked in the admissible
Steenrod basis, so no full-Milnor truncation is involved in this replay.
"""
from pathlib import Path
import sys,json,hashlib,math,ast,time
from functools import lru_cache
from collections import Counter,defaultdict
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
sys.path.insert(0,str(HERE))
from surface_first_extension_adem_constraints import SurfaceThomModule
from first_extension_adem_constraints import bits
DIR=Path(__file__).resolve().parent
HELPER=HERE/'normalized_bar_chain_from_surface_certificate.py'
assert hashlib.sha256(HELPER.read_bytes()).hexdigest()=='37d0ff4ab55ae9bff96afaa567bf52cdbc88785c24e635a50b60809da888103d'
SOURCE=DIR/'SURFACE_ADEM_EXTENSION_4_18_EXTRA_1.json'
assert hashlib.sha256(SOURCE.read_bytes()).hexdigest()=='0182dca6ebcb42b7a74a662ad19e5b63107a6fe6c3f38f8ae834b4165e8bc926'
OLD=DIR/'NORMALIZED_BAR_CHAIN_4_10_ENLARGED_PRIMARY.json'
assert hashlib.sha256(OLD.read_bytes()).hexdigest()=='d7837efe7d05e2df8bc15f7c074fb9dfe772756c0f67114a935e6aaefc4322b6'
raw=json.loads(SOURCE.read_text());old=json.loads(OLD.read_text())
module=SurfaceThomModule((4,18),0);start=time.monotonic()
names={'toggle','add','coeff','literal_row','adem_two_chain','homotopy','reduce_one'}
nodes=[n for n in ast.parse(HELPER.read_text()).body if isinstance(n,ast.FunctionDef)and n.name in names]
assert {n.name for n in nodes}==names
exec(compile(ast.Module(body=nodes,type_ignores=[]),str(HELPER),'exec'),globals())
certificate=next(x['adem_witness']for x in raw['linear_dependencies']if x['character_labels']==['primary_y1'])
target={(x['Sq'],module.index[tuple(x['monomial'])])for x in raw['characters']['primary_y1']['terms']}
chain=set();r0=set();r1=set()
for n,j in target:add(chain,homotopy(n,j));add(r0,reduce_one(n,j))
for row in certificate:
 a,b=row['a'],row['b'];j=module.index[tuple(row['monomial'])]
 add(chain,adem_two_chain(a,b,j))
 for n,k in literal_row(a,b,j):add(chain,homotopy(n,k));add(r1,reduce_one(n,k))
assert r0==r1

def product_admissible(a,b):
 if a>=2*b:return [(a,b)]
 out=[]
 for j in range(a//2+1):
  if coeff(b-j-1,a-2*j):out.append((a+b,)if j==0 else(a+b-j,j))
 assert all(len(z)==1 or z[0]>=2*z[1]for z in out)
 return out

def boundary(C):
 out=set()
 for a,b,j in C:
  assert a>0 and b>0 and a+b+module.degrees[j]==26
  for op in product_admissible(a,b):toggle(out,(op,j))
  for k in bits(module.square_column(b,j)):toggle(out,((a,),k))
 return out
expected={((n,),j)for n,j in target}
assert boundary(chain)==expected
# H8 = (z+t)^8 = z8+t8; literal coefficient multiplication.
def times_H8(monomial):
 for coord in (2,3):
  v=list(monomial);v[coord]+=8;v=tuple(v)
  if v in module.index:yield module.index[v]
transport=set();oldtarget=set()
for q in old['bar_two_chain']:
 for j in times_H8(q['monomial']):toggle(transport,(q['outer_Sq'],q['inner_Sq'],j))
for q in old['bar_one_cycle']:
 for j in times_H8(q['monomial']):toggle(oldtarget,((q['Sq'],),j))
assert boundary(transport)==oldtarget
D=chain^transport;difference=expected^oldtarget
assert boundary(D)==difference
module_boundary=0
for (n,),j in difference:module_boundary^=module.square_column(n,j)
assert not module_boundary
pairs=defaultdict(list)
for a,b,j in sorted(D):pairs[(a,b)].append(module.basis[j])
report={'scope':__doc__,'degree':26,'new_chain_terms':len(chain),'old_chain_terms':len(old['bar_two_chain']),
 'transported_chain_terms':len(transport),'difference_chain_terms':len(D),
 'all_three_literal_boundaries_verified_in_admissible_basis':True,'difference_module_boundary_zero':True,
 'difference_one_chain':[{'operation':list(op),'monomial':module.basis[j]}for op,j in sorted(difference)],
 'difference_two_chain_by_square_pair':[{'outer_Sq':a,'inner_Sq':b,'coefficient_monomials':v}for(a,b),v in sorted(pairs.items())],
 'high_outer_pairs':[{'outer_Sq':a,'inner_Sq':b,'coefficient_monomials':v}for(a,b),v in sorted(pairs.items())if a>=8],
 'dependencies':[{'path':str(p.relative_to(ROOT)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}for p in(SOURCE,OLD,HELPER,Path(__file__))],
 'elapsed_seconds':time.monotonic()-start}
out=ROOT/'build/auxiliary/NORMALIZED_BAR_DIFFERENCE_4_18_VERSUS_4_10.json'
out.parent.mkdir(parents=True, exist_ok=True);out.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'path':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
 'chain_terms':len(chain),'difference_terms':len(D),'high_outer_pairs':report['high_outer_pairs'],
 'elapsed_seconds':report['elapsed_seconds']},indent=2))
