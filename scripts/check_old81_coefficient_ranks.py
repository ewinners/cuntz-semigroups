"""Independent exact old81 coefficient ranks from the proved Frobenius duality.

Only ordinary polynomial squares are used; no repository matrices, selected
rows, inverse masks, rank engines or action routines are imported.
"""
from pathlib import Path
from functools import lru_cache
from math import comb
import argparse,hashlib,json,time

START=time.monotonic()
ROOT=Path(__file__).resolve().parents[1]
BASIS=[(x,y,z) for x in range(6) for y in range(9) for z in range(37)]
INDEX={m:i for i,m in enumerate(BASIS)}
SIZE=len(BASIS)
def bits(x):
    while x:
        b=x&-x;yield b.bit_length()-1;x^=b

def pc(n,k):return (comb(n,k)&1) if 0<=k<=n else 0

@lru_cache(None)
def sq_column(degree,n,index):
    x,y,z=BASIS[index];w=degree-x-y-z;out=0
    for a in range(min(n,5-x)+1):
        if not pc(x,a):continue
        for b in range(min(n-a,8-y)+1):
            if not pc(y,b):continue
            for c in range(min(n-a-b,36-z)+1):
                d=n-a-b-c
                if pc(z,c) and pc(w,d):out^=1<<INDEX[(x+a,y+b,z+c)]
    return out

def sq(degree,n,value):
    out=0
    for i in bits(value):out^=sq_column(degree,n,i)
    return out

def mul(value,terms):
    out=0
    for i in bits(value):
        x,y,z=BASIS[i]
        for a,b,c in terms:
            if x+a<6 and y+b<9 and z+c<37:out^=1<<INDEX[(x+a,y+b,z+c)]
    return out

def rank(vectors):
    piv={}
    for v in vectors:
        while v:
            k=v.bit_length()-1
            if k not in piv:piv[k]=v;break
            v^=piv[k]
    return len(piv)

def kernel_restrict(domain,action):
    piv={};null=[]
    for x in domain:
        image=action(x);witness=x
        while image:
            k=image.bit_length()-1
            if k not in piv:piv[k]=(image,witness);break
            a,b=piv[k];image^=a;witness^=b
        if not image:
            assert witness
            null.append(witness)
    return null

K=[1<<i for i in range(SIZE)];stages=[];socles={}
for n in [1,2,4,8,16]:
    K=kernel_restrict(K,lambda v:sq(127,n,v))
    socles[n]=K[:]
    stages.append({'operation':n,'common_kernel':len(K),'incoming_rank':SIZE-len(K)})
    print(stages[-1],flush=True)
assert [s['incoming_rank'] for s in stages]==[999,1749,1968,1995,1998]
odd_x=sum(1<<i for i,m in enumerate(BASIS) if m[0]%2)
D=socles[4]
even_target_dim=rank([v&odd_x for v in D])
assert len(D)==30 and even_target_dim==28
Uann=socles[8]
intersection_ann=len(Uann)-rank([v&odd_x for v in Uann])
u_dim=len(D)-len(Uann)
u_even_intersection=u_dim+even_target_dim-(len(D)-intersection_ann)
assert (u_dim,u_even_intersection)==(27,26)

A=[(2,0,0),(0,0,2)]
A2plusB=[(4,0,0),(0,0,4),(0,4,0),(2,0,2)]
def Lstar(v,include_A_S2):
    h=sq(127,8,v)
    out=sq(135,4,h)^sq(136,3,sq(135,1,h))^mul(h,A2plusB)
    if include_A_S2:out^=sq(137,2,mul(h,A))
    return out

composite={}
for label,flag in [('L8',True),('L2',False)]:
    ann=kernel_restrict(D,lambda v:Lstar(v,flag))
    full_rank=len(D)-len(ann)
    ann_even=len(ann)-rank([v&odd_x for v in ann])
    even_intersection=full_rank+even_target_dim-(len(D)-ann_even)
    composite[label]={'rank':full_rank,'even_target_intersection':even_intersection}
assert composite=={'L8':{'rank':27,'even_target_intersection':26},'L2':{'rank':25,'even_target_intersection':24}}


parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--output',type=Path,default=ROOT/'build/verification/old81-coefficient-ranks.json')
args=parser.parse_args()
receipt={'status':'PASS',
 'method':'Ordinary polynomial Steenrod squares and exact F2 elimination via Frobenius adjunction; no historical producer, inverse-row labels or coefficient payloads are imported.',
 'old81_dimension':SIZE,'rank_stages':stages,'low_quotient_dimension':len(D),'even_target_dimension':even_target_dim,
 'Sq8_rank':u_dim,'Sq8_even_target_intersection':u_even_intersection,'composite_ranks':composite,
 'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
 'seconds':time.monotonic()-START,
 'scope':'Invariant coefficient ranks only. Frozen old81 inverse-row names, scalar catalogs, chosen q28 values, physical E8/composite chains and their observer instantiations are not reconstructed.'}
args.output.parent.mkdir(parents=True,exist_ok=True)
args.output.write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps(receipt,indent=2))
