#!/usr/bin/env python3
"""Convert one frozen first-extension certificate to a literal normalized bar chain.

No constraint elimination is performed. Composite-square recursion homotopies
are retained, and the resulting boundary is checked in the full Milnor algebra.
"""
from pathlib import Path
import sys,json,hashlib,math,time,importlib.util
from functools import lru_cache
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from surface_first_extension_adem_constraints import SurfaceThomModule
from first_extension_adem_constraints import bits
ROOT=HERE.parents[1]
DIR=Path(__file__).resolve().parent
SOURCE=DIR/'SURFACE_ADEM_EXTENSION_4_10_EXTRA_1.json'
EXPECTED='5957649c6fb81c80d7f508d21b356d5249f2645826f6c0b43e408ebf01077aed'
assert hashlib.sha256(SOURCE.read_bytes()).hexdigest()==EXPECTED
raw=json.loads(SOURCE.read_text());module=SurfaceThomModule((4,10),0)
assert module.top==18
certificate=next(x['adem_witness'] for x in raw['linear_dependencies']
                 if x['character_labels']==['primary_y1'])
target=[(x['Sq'],module.index[tuple(x['monomial'])])
        for x in raw['characters']['primary_y1']['terms']]
start=time.monotonic()

def toggle(s,x):
    if x in s:s.remove(x)
    else:s.add(x)

def add(s,v):
    s.symmetric_difference_update(v)


def coeff(n,k):
    return n>=0 and 0<=k<=n and math.comb(n,k)%2


def literal_row(a,b,j):
    out=set()
    for k in bits(module.square_column(b,j)):toggle(out,(a,k))
    for i in range(a//2+1):
        if coeff(b-1-i,a-2*i):
            for k in bits(module.square_column(i,j)):toggle(out,(a+b-i,k))
    return out


def adem_two_chain(a,b,j):
    """Boundary is literal_row, using the ordinary left-operation order."""
    assert a>0 and b>0 and a<2*b
    out={(a,b,j)}
    for i in range(1,a//2+1):
        if coeff(b-1-i,a-2*i):toggle(out,(a+b-i,i,j))
    return out


@lru_cache(None)
def homotopy(n,j):
    """dH([Sq^n]m) = [Sq^n]m + its power-square first-row reduction."""
    assert n>0
    if n&(n-1)==0:return frozenset()
    a=n&-n;b=n-a
    assert coeff(b-1,a)==1
    out=adem_two_chain(a,b,j)
    # The a term is already a power square; only the remaining terms recurse.
    for i in range(1,a//2+1):
        if coeff(b-1-i,a-2*i):
            for k in bits(module.square_column(i,j)):add(out,homotopy(n-i,k))
    return frozenset(out)


@lru_cache(None)
def reduce_one(n,j):
    if n&(n-1)==0:return frozenset({(n,j)})
    a=n&-n;b=n-a;out=set()
    for k in bits(module.square_column(b,j)):add(out,reduce_one(a,k))
    for i in range(1,a//2+1):
        if coeff(b-1-i,a-2*i):
            for k in bits(module.square_column(i,j)):add(out,reduce_one(n-i,k))
    return frozenset(out)


chain=set();target_reduction=set();row_reduction=set()
for n,j in target:
    add(chain,homotopy(n,j));add(target_reduction,reduce_one(n,j))
for row in certificate:
    a,b=row['a'],row['b'];j=module.index[tuple(row['monomial'])]
    add(chain,adem_two_chain(a,b,j))
    for n,k in literal_row(a,b,j):
        add(chain,homotopy(n,k));add(row_reduction,reduce_one(n,k))
assert row_reduction==target_reduction
assert all(a>0 and b>0 and a+b+module.degrees[j]==module.top for a,b,j in chain)

# Independent representation of the bar boundary in the existing full
# Steenrod algebra, rather than only a power-square functional mask.
import repeated_line_boundary_primary_functionals as full
core=full.core;core.configure_algebra('full',module.top)
boundary=set()
for a,b,j in chain:
    aa=core.AI[(a,0,0,0)];bb=core.AI[(b,0,0,0)]
    # core.MUL uses opposite multiplication: inner b then outer a.
    for c in core.bits(core.MUL[bb][aa]):toggle(boundary,(c,j))
    for k in bits(module.square_column(b,j)):toggle(boundary,(aa,k))
expected=set()
for n,j in target:toggle(expected,(core.AI[(n,0,0,0)],j))
assert boundary==expected,('literal normalized bar boundary mismatch',len(boundary^expected))
module_boundary=0
for n,j in target:module_boundary^=module.square_column(n,j)
assert module_boundary==0

# Check the report power-coordinate convention independently as well.
variables=[(q['Sq'],module.index[tuple(q['monomial'])]) for q in raw['variables']]
mask=sum(1<<i for i,q in enumerate(variables) if q in target_reduction)
assert mask==int(raw['characters']['primary_y1']['functional_mask_hex'],16)
report={'scope':__doc__,'source_report':{'path':str(SOURCE.relative_to(ROOT)),'sha256':EXPECTED},
 'weights':[4,10],'enlarged_factor':1,'total_degree':module.top,
 'normalized_chain_convention':'[Sq^a | Sq^b] tensor monomial U; both a,b positive; ordinary left Steenrod composition',
 'source_adem_rows':len(certificate),'bar_two_chain_terms':len(chain),
 'literal_full_milnor_boundary_equals_primary_cycle':True,'primary_module_boundary_zero':True,
 'power_reduction_matches_frozen_functional':True,
 'bar_one_cycle':[{'Sq':n,'monomial':module.basis[j]}for n,j in sorted(target)],
 'bar_two_chain':[{'outer_Sq':a,'inner_Sq':b,'monomial':module.basis[j]}
                  for a,b,j in sorted(chain)],
 'operation_bounds':{'largest_outer':max(a for a,b,j in chain),
                     'largest_inner':max(b for a,b,j in chain)},
 'dependencies':[{'path':str(p.relative_to(ROOT)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
                 for p in (Path(__file__),HERE/'surface_first_extension_adem_constraints.py',
                           HERE/'first_extension_adem_constraints.py',full.defs.CORE)],
 'elapsed_seconds':time.monotonic()-start}
out=ROOT/'build/auxiliary/NORMALIZED_BAR_CHAIN_4_10_ENLARGED_PRIMARY.json'
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'path':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
 'terms':len(chain),'source_rows':len(certificate),'operation_bounds':report['operation_bounds'],
 'elapsed_seconds':report['elapsed_seconds']},indent=2))
