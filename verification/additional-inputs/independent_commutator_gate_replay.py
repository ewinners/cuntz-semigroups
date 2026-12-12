#!/usr/bin/env python3
"""Replay every saved closed-input kernel and its square without the producer.

The square evaluator uses a directly multiplied Thom polynomial and ordinary
Cartan monomial squares, independently of the producer's factorwise formula.
"""
from pathlib import Path
from itertools import product
from functools import lru_cache
from math import comb
import importlib.util,json,hashlib,time
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('R',HERE/'independent_primitive_reduction_replay.py');R=importlib.util.module_from_spec(spec);spec.loader.exec_module(R)

def mul(p,q):return {e for e in R.mul(p,q) if sum(e)<=8}
def exponent_poly(power,coords):
    out=set()
    for d in range(9):
        parity=comb((d-power-1) if power<0 else power,d)%2 if power<0 or d<=power else 0
        if not parity:continue
        if len(coords)==1:
            e=[0]*4;e[coords[0]]=d
            if R.valid(e):R.flip(out,tuple(e))
        else:
            for a in range(d+1):
                if comb(d,a)%2:
                    e=[0]*4;e[coords[0]]=a;e[coords[1]]=d-a
                    if R.valid(e):R.flip(out,tuple(e))
    return out
W={(0,0,0,0)}
for n,coords in [(2,(0,2)),(4,(1,2)),(18,(3,)),(-6,(0,)),(-10,(1,)),(-37,(3,2))]:W=mul(W,exponent_poly(n,coords))
WB={n:tuple(e for e in W if sum(e)==n) for n in range(9)}

@lru_cache(None)
def sqcol(n,e):
    choices=[tuple(j for j in range(min(n,a)+1) if comb(a,j)%2) for a in e]
    out=set()
    for ds in product(*choices):
        rem=n-sum(ds)
        if rem<0:continue
        for w in WB[rem]:
            f=tuple(a+b+c for a,b,c in zip(e,ds,w))
            if R.valid(f):R.flip(out,f)
    return frozenset(out)
def sq(n,p):return R.plus(*(sqcol(n,e) for e in p))
def rank(rows):
    piv={}
    for v in rows:
        while v:
            p=v.bit_length()-1
            if p not in piv:piv[p]=v;break
            v^=piv[p]
    return len(piv)

def main():
    start=time.monotonic();record=json.loads((HERE/'CLOSED_PRIMITIVE_COMMUTATOR_GATE_4_APPEND_18.json').read_text());short=json.loads((HERE/'EXPLICIT_MISSING_NONPRIMITIVE_RELATION.json').read_text());dual=set(map(tuple,record['dual_witness']));groups={1:[],2:[]};checks=0
    for row in record['closed_input_kernel_certificates']:
        i=row['i'];m=set(map(tuple,row['m']));sm=set(map(tuple,row['Sq_m']))
        assert not R.Q(i,m);assert sq(2**(i+1),m)==sm
        assert R.Q(i+1,m)==R.Q(i,sm)
        value=sum((i+1,*e) in dual for e in R.project(m))+sum((i,*e) in dual for e in R.project(sm))
        assert value%2==0;groups[i].append(m);checks+=1
    kernel=[]
    for kr in record['kernel_spaces']:
        i=kr['i'];n=kr['source_degree'];A=[e for e in product(*(range(c+1) for c in R.CAP)) if sum(e)==n];B=[e for e in product(*(range(c+1) for c in R.CAP)) if sum(e)==n+2**(i+1)-1];ia={e:k for k,e in enumerate(A)};ib={e:k for k,e in enumerate(B)}
        independent=rank(sum(1<<ia[e] for e in p) for p in groups[i]);qr=rank(sum(1<<ib[f] for f in R.Q(i,{e})) for e in A)
        assert independent==len(A)-qr==kr['kernel_dimension'];assert qr==kr['rank']
        kernel.append({'i':i,'domain_dimension':len(A),'rank':qr,'saved_kernel_basis_rank':independent,'kernel_complete':True})
    B=R.reduced_bases();kcols=0
    for i in (1,2,3):
        for j in range(i,4):
            for e in B.get(26-(2**(i+1)-1)-(2**(j+1)-1),[]):
                value=sum((i,*f) in dual for f in R.P(j,{e}))
                if i!=j:value+=sum((j,*f) in dual for f in R.P(i,{e}))
                assert value%2==0;kcols+=1
    p=R.newp();target={(i,*e) for i in (1,2,3) for e in R.project({f for f in p if sum(f)==26-(2**(i+1)-1)})};assert sum(e in dual for e in target)%2==1
    m=set(map(tuple,short['m']));assert not R.Q(2,m);assert sq(8,m)==set(map(tuple,short['Sq8_m']));assert R.project(m)==set(map(tuple,short['pi_m']))
    eight=set(map(tuple,json.loads((HERE/'PRIMITIVE_GATE_4_APPEND_18.json').read_text())['dual_witness']));assert sum((3,*e) in eight for e in R.project(m))%2==1
    # A four-term factorization proves annihilation of the entire Q2 kernel
    # directly, without referring to any selected kernel basis.
    fac=json.loads((HERE/'FOUR_TERM_DUAL_Q2_FACTORIZATION.json').read_text());mu=set(map(tuple,fac['mu_original_z_monomials']));lam=set(map(tuple,fac['lambda_reduced_u_monomials']));fact=0
    for e in product(*(range(c+1) for c in R.CAP)):
        if sum(e)==11:
            assert sum(f in mu for f in R.Q(2,{e}))%2==sum(f in lam for f in R.project({e}))%2;fact+=1
    inputs=['primitive_commutator_gate.py','CLOSED_PRIMITIVE_COMMUTATOR_GATE_4_APPEND_18.json','EXPLICIT_MISSING_NONPRIMITIVE_RELATION.json','FOUR_TERM_DUAL_Q2_FACTORIZATION.json']
    receipt={'schema':'gp-independent-closed-primitive-commutator-replay-v1','all_checks_passed':True,'direct_Thom_twist_terms_through_eight':len(W),'closed_input_certificates_checked':checks,'complete_kernel_checks':kernel,'koszul_columns_checked':kcols,'four_term_dual_primary_value':1,'eight_term_dual_missing_relation_value':1,'four_term_Q2_factorization_checks':fact,'all_Sq4_Sq8_coefficients_replayed_independently':True,'scope':'Exact nonimage only for the primitive plus all closed-input primitive commutator span. It is not a full-A nonimage.','seconds':time.monotonic()-start,'inputs':{f:hashlib.sha256((HERE/f).read_bytes()).hexdigest() for f in inputs},'verifier_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    out=HERE/'INDEPENDENT_COMMUTATOR_GATE_REPLAY.json';out.write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt,indent=2))

if __name__=='__main__':main()
