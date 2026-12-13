"""Literal actual two-bar proof for the freshly reconstructed T603 bank."""
from pathlib import Path
from functools import lru_cache
import json,time,hashlib
from baer_scalar_engine import actpoly,basis
from baer_adjoint_verification import C

OUT=Path(__file__).resolve().parent
START=time.time();D=603
cert=json.loads((OUT/'baer_target603_candidate_certificate.json').read_text())
coords=cert['coords']

def add(d,k,m):
    if not m:return
    d[k]=d.get(k,0)^m
    if not d[k]:del d[k]

def merge(d,c):
    for k,m in c.items():add(d,k,m)

@lru_cache(None)
def actual_product(a,b):
    if a>=2*b:return ((a,b),)
    return tuple((a+b-j,j) if j else (a+b,)
                 for j in range(a//2+1) if C(b-j-1,a-2*j))

records=[];rows=[];bars=odd=profiles=0
for rec in cert['positive_boundary_recipes']:
    cache={}
    def completed(a,b,m):
        assert 0<a<2*b
        out={(2*a,2*b):m}
        for k in range(1,a+1):
            if C(2*b-k-1,2*a-2*k):add(out,(2*(a+b)-k,k),m)
        return out
    def H(n,m):
        key=(n,m)
        if key in cache:return cache[key]
        if not m or not n or n&(n-1)==0:
            cache[key]={};return {}
        a=n&-n;b=n-a;e=D-n
        assert C(b-1,a)
        out=completed(a,b,m)
        merge(out,H(a,actpoly(b,e,m)))
        for k in range(1,a//2+1):
            if C(b-k-1,a-2*k):merge(out,H(n-k,actpoly(k,e,m)))
        cache[key]=out;return out
    a,b,j=rec['half_a'],rec['half_b'],rec['coefficient_t'];e=D-a-b;m=1<<j
    chain=completed(a,b,m)
    merge(chain,H(a,actpoly(b,e,m)))
    for k in range(a//2+1):
        if C(b-k-1,a-2*k):merge(chain,H(a+b-k,actpoly(k,e,m)))
    actual={}
    for (u,v),coeff in chain.items():
        assert u>0 and v>0 and (u+v)%2==0
        degree=D-(u+v)//2
        allowed=sum(1<<t for t in basis(degree))
        assert coeff&~allowed==0
        profiles+=1;bars+=coeff.bit_count();odd+=(v%2)*coeff.bit_count()
        for word in actual_product(u,v):add(actual,word,coeff)
        if v%2==0:add(actual,(u,),actpoly(v//2,degree,coeff))
    expected={};row=int(rec['normalized_row_hex'],16);q=row
    while q:
        z=q&-q;i=z.bit_length()-1;q^=z
        n,t=coords[i];add(expected,(2*n,),1<<t)
    assert actual==expected,('literal boundary mismatch',len(rows),a,b,j)
    rows.append(row);expression=int(rec['echelon_expression_hex'],16);value=0
    while expression:
        z=expression&-expression;i=z.bit_length()-1;expression^=z;value^=rows[i]
    assert value==int(rec['echelon_row_hex'],16)
    assert value.bit_length()-1==rec['pivot']
    records.append(hashlib.sha256(json.dumps([[u,v,hex(c)] for (u,v),c in sorted(chain.items())],separators=(',',':')).encode()).hexdigest())
    if len(rows)%200==0:print(json.dumps({'actual_positive_chains':len(rows),'bars':bars,'seconds':round(time.time()-START,2)}),flush=True)

assert len(set(rec['pivot'] for rec in cert['positive_boundary_recipes']))==len(rows)==1081
receipt={'schema':'fresh-target603-literal-positive-actual-bank-v1','passed':True,
         'positive_chains':len(rows),'independent_positive_rank':1081,
         'actual_monomial_bars':bars,'actual_odd_inner_bars':odd,
         'grouped_coefficient_profiles':profiles,'all_actual_differentials_match':True,
         'all_echelon_expressions_match':True,'actual_chain_hashes':records,
         'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         'seconds':time.time()-START,
         'scope':'Positive upper bound H1(T120)603 dimension<=2; with the separately all-Adem-verified two duals and identity witness pairing, dimension exactly2.'}
tmp=OUT/'baer_target603_actual_bank_receipt.tmp';tmp.write_text(json.dumps(receipt,indent=2)+'\n');tmp.replace(OUT/'baer_target603_actual_bank_receipt.json')
print(json.dumps({k:v for k,v in receipt.items() if k!='actual_chain_hashes'},indent=2),flush=True)
