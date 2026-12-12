"""Bounded exact A(1)-primitive image test for the actual sigma coextension.

Algebraic test only until the HZ-module cycle and ko-filtration-zero comparison
are independently audited. No secondary-index value is inferred by this script.
"""
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path
import json,hashlib

LIMITS=(5,7,7)
def xor_sets(*sets):
 out=set()
 for s in sets:
  for x in s:
   if x in out:out.remove(x)
   else:out.add(x)
 return out

def mul(a,b):
 out=set()
 for x in a:
  for y in b:
   z=tuple(u+v for u,v in zip(x,y))
   if all(u<=v for u,v in zip(z,LIMITS)):
    out=xor_sets(out,{z})
 return out
one={(0,0,0)}
lin=one|{(0,1,0),(0,0,1)}
w=mul({(0,0,0),(0,0,2),(2,0,2),(4,0,0)},mul(mul(lin,lin),lin))

def sq(n,value,twisted=False):
 if n<0 or n%2:return set()
 out=set()
 for e in value:
  for t in (w if twisted else one):
   left=n//2-sum(t)
   if left<0:continue
   for a in range(left+1):
    for b in range(left-a+1):
     c=left-a-b;ds=(a,b,c)
     if all(d<=u and comb(u,d)%2 for u,d in zip(e,ds)):
      z=tuple(u+d+v for u,d,v in zip(e,ds,t))
      if all(u<=v for u,v in zip(z,LIMITS)):out=xor_sets(out,{z})
 return out

def act(seq,value,twisted=False):
 for n in reversed(seq):value=sq(n,value,twisted)
 return value

@lru_cache(None)
def chi_sq(n,monomial):
 if n==0:return frozenset({monomial})
 out=set()
 for i in range(1,n+1):out=xor_sets(out,sq(i,chi_sq(n-i,monomial)))
 return frozenset(out)

def chi_act(seq,value):
 # chi reverses products, so rightmost conjugate action is the first square.
 for n in seq:
  out=set()
  for m in value:out=xor_sets(out,chi_sq(n,m))
  value=out
 return value

@lru_cache(None)
def adem(seq):
 seq=tuple(n for n in seq if n)
 for k in range(len(seq)-1):
  a,b=seq[k:k+2]
  if a<2*b:
   out=set()
   for j in range(a//2+1):
    top=b-j-1;bottom=a-2*j
    if top>=0 and 0<=bottom<=top and comb(top,bottom)%2:
     out=xor_sets(out,adem(seq[:k]+(a+b-j,j)+seq[k+2:]))
   return frozenset(out)
 return frozenset({seq})

@lru_cache(None)
def admissible(n,maxfirst=None):
 if n==0:return ((),)
 out=[]
 for first in range(1,n+1):
  if maxfirst is not None and first>maxfirst:continue
  for rest in admissible(n-first,first//2):out.append((first,)+rest)
 return tuple(out)

@lru_cache(None)
def coproduct(seq):
 out={((),())}
 for n in seq:
  terms=set()
  for a,b in out:
   for i in range(n+1):
    aa=a+((i,) if i else ());bb=b+((n-i,) if n-i else ())
    terms=xor_sets(terms,{(aa,bb)})
  out=terms
 return tuple(out)

def sigma_functional(seq):
 return sum(seq)==8 and (8,) in adem(seq)

def target_functional(seq,a):
 value=0
 for left,right in coproduct(seq):
  if sigma_functional(left):
   value^=int((2,1,0) in chi_act(right,{a}))
 return value

basis=sorted([m for m in product(range(6),range(8),range(8)) if sum(m)==7])
index={m:i for i,m in enumerate(basis)}
def bits(poly):return sum(1<<index[m] for m in poly if m in index)

constraints=[]
for m in product(range(6),range(8),range(8)):
 if sum(m)==6:constraints.append((bits(sq(2,{m},True)),0,{"kind":"A1 primitive","input":m}))
for i in range(6):
 for j in range(8):
  d=2*(i+j)
  if d>14:continue
  a=(i,j,0)
  for seq in admissible(14-d):
   if seq and seq[-1]==1:continue
   poly=mul({a},act(seq,one,True))
   constraints.append((bits(poly),target_functional(seq,a),{"kind":"target","square_sequence":seq,"base_monomial":a,"thom_image":sorted(poly)}))

# exact row reduction, retaining a contradiction witness if no solution exists
piv={};bad=None
for rowno,(row,rhs,label) in enumerate(constraints):
 v=row;b=rhs;witness=1<<rowno
 while v:
  k=v.bit_length()-1
  if k not in piv:
   piv[k]=(v,b,witness);break
  u,c,z=piv[k];v^=u;b^=c;witness^=z
 if not v and b:
  bad=witness;break
sol=None
if bad is None:
 sol=0
 for k in sorted(piv):
  v,b,_=piv[k]
  if ((v&sol).bit_count()%2)^b:sol|=1<<k
 assert all(((v&sol).bit_count()%2)==b for v,b,_ in constraints)

report={"scope":__doc__,"thom_degree":14,"thom_dimension":len(basis),"constraint_count":len(constraints),"consistent":bad is None,
 "solution_support":[basis[i] for i in range(len(basis)) if sol is not None and (sol>>i)&1],
 "contradiction":[{"rhs":b,**label} for i,(v,b,label) in enumerate(constraints) if bad is not None and (bad>>i)&1],
 "target_nonzero_constraints":[label for v,b,label in constraints if b],
 "self_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
Path(__file__).with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:report[k] for k in ['thom_dimension','constraint_count','consistent','solution_support','contradiction']},indent=2))
