#!/usr/bin/env python3
"""Exact finite certificate for the signed-permutation square.
Standard library only. No floating point or external character tables.
"""
import itertools, collections, json, hashlib
from pathlib import Path

def signed_group(n):
    return [tuple(s*p for s,p in zip(signs,perm))
            for perm in itertools.permutations(range(1,n+1))
            for signs in itertools.product((-1,1), repeat=n)]

def mul(a,b):
    return tuple((1 if v>0 else -1)*a[abs(v)-1] for v in b)

def inv(a):
    ans=[0]*len(a)
    for i,v in enumerate(a): ans[abs(v)-1]=(1 if v>0 else -1)*(i+1)
    return tuple(ans)

def diag_blocks(*blocks):
    out=[];offset=0
    for block in blocks:
        out += [(1 if v>0 else -1)*(abs(v)+offset) for v in block]
        offset += len(block)
    return tuple(out)

def q_columns(v,z):
    out=[None]*4
    for positions,block in [((0,2),v),((1,3),z)]:
        for src,w in zip(positions,block):
            out[src]=(1 if w>0 else -1)*(positions[abs(w)-1]+1)
    return tuple(out)

B2=signed_group(2); B4=signed_group(4); e2=(1,2); e8=tuple(range(1,9))
def k1(u,z,w): return diag_blocks(diag_blocks(u,z),u,w)
def k2(v,z,w): return diag_blocks(q_columns(v,z),w,v)
K1={k1(u,z,w) for u,z,w in itertools.product(B2,repeat=3)}
K2={k2(v,z,w) for v,z,w in itertools.product(B2,repeat=3)}
G={diag_blocks(q,x,y) for q,x,y in itertools.product(B4,B2,B2)}
H={tuple(s*(i+1) for i,s in enumerate((a,b,c,d,a,b,a,c)))
   for a,b,c,d in itertools.product((-1,1),repeat=4)}
assert len(G)==24576 and len(K1)==len(K2)==512 and len(H)==16
assert K1 & K2 == H
flip=(-1,2); swap=(2,1)
gens=[]
for embed in (k1,k2):
    for pos in range(3):
        for gen in (flip,swap):
            args=[e2,e2,e2];args[pos]=gen;gens.append(embed(*args))
seen={e8};todo=collections.deque([e8])
while todo:
    x=todo.popleft()
    for gen in gens:
        y=mul(gen,x)
        if y not in seen:seen.add(y);todo.append(y)
assert seen==G
h=tuple(s*(i+1) for i,s in enumerate((1,-1,-1,1,1,-1,1,-1)))
hp=tuple(-v for v in h)
for g in [k1(swap,swap,swap),k2(swap,swap,swap)]:
    assert mul(mul(g,h),inv(g))==hp

def char(mask,signs):
    result=1
    for k in range(4):
        if (mask>>k)&1:result*=signs[k]
    return result

ell=[(char(mask,(1,-1,-1,1))-char(mask,(-1,1,1,-1)))//2
     for mask in range(16)]
assert [ell[1<<k] for k in range(4)]==[1,-1,-1,1]

def polymul(a,b):
    out=collections.Counter()
    for x,c in a.items():
        for y,d in b.items():out[x^y]+=c*d
    return dict(out)

def tree_certificate(edges):
    choices=[]
    for i,j in edges:
        choices.append([{0:1},{(1<<i)^(1<<j):1},{1<<i:1,1<<j:1}])
    columns=[]
    for factors in itertools.product(*choices):
        p={0:1}
        for f in factors:p=polymul(p,f)
        assert sum(ell[m]*c for m,c in p.items())==0
        columns.append(p)
    even=set()
    for factors in itertools.product(*[c[:2] for c in choices]):
        p={0:1}
        for f in factors:p=polymul(p,f)
        assert len(p)==1 and list(p.values())==[1]
        even.add(next(iter(p)))
    assert even=={m for m in range(16) if m.bit_count()%2==0}
    pairs=set()
    for special in range(3):
        pools=[([c[2]] if k==special else c[:2]) for k,c in enumerate(choices)]
        for factors in itertools.product(*pools):
            p={0:1}
            for f in factors:p=polymul(p,f)
            assert len(p)==2 and set(p.values())=={1}
            a,b=sorted(p);assert a.bit_count()%2 and b.bit_count()%2
            assert ell[a]==-ell[b] and abs(ell[a])==1
            pairs.add((a,b))
    odd={m for m in range(16) if m.bit_count()%2}
    reached={next(iter(odd))}
    while True:
        new=reached|{b for a,b in pairs if a in reached}|{a for a,b in pairs if b in reached}
        if new==reached:break
        reached=new
    assert reached==odd and len(pairs)==12
    # Eight even basis vectors plus the connected, signed-bipartite
    # odd pair relations give a saturated rank-15 image with quotient Z.
    return {"tree_edges":edges,"restriction_polynomials":columns,
            "even_basis_masks":sorted(even),"odd_cube_pairs":sorted(pairs),
            "image_rank":15,"quotient":"Z","quotient_functional":ell}

result={
 "group_orders":{"G":len(G),"K1":len(K1),"K2":len(K2),"H":len(H)},
 "intersection_exact":True,"generated_group_exact":True,
 "h":h,"h_prime":hp,"both_conjugacies_exact":True,
 "H_character_mask_order":"a,b,c,d are bits 0,1,2,3",
 "ell":ell,
 "K1":tree_certificate([(0,1),(2,3),(0,2)]),
 "K2":tree_certificate([(0,2),(1,3),(0,1)]),
 "full_combined_restriction_cokernel":"Z via ell",
 "positive_label_functional":[1,-1,-1,1],
 "masked_product_detected":1
}
print(json.dumps(result,indent=2,sort_keys=True))
