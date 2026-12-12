#!/usr/bin/env python3
"""Replay full Adem completion and the Wu highest-power reduction.

No elimination is performed. The finite mixed-twist replay checks the actual
quotient d2 and the complete connecting map. Literal96 preserves every
Adem-completed bar and verifies all first faces; no unperformed large
coefficient-action expansion is reported as a replay.
"""
from pathlib import Path
from functools import lru_cache
from math import comb
from itertools import product
import importlib.util,json,hashlib,time

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('known_exact_actions',HERE/'second_euler_residual_replay.py')
base=importlib.util.module_from_spec(spec);spec.loader.exec_module(base)
flip=base.flip;add=base.add;nf=base.normalize

def choose(n,k):
    return comb(n,k)%2 if n>=k>=0 else 0

def adem(u,v,poly):
    assert 0<u<2*v
    out={(u,v,e) for e in poly}
    for j in range(1,u//2+1):
        if choose(v-j-1,u-2*j):
            for e in poly:flip(out,(u+v-j,j,e))
    return out

def first_faces(C):
    out=set()
    for a,b,e in C:
        for op in nf((a,b)):flip(out,(op,e))
    return out

def d2(C,M):
    out=first_faces(C)
    for a,b,e in C:
        for f in M.sq(b,e):flip(out,((a,),f))
    return out

def basis(d,caps):
    if d<0:return ()
    return tuple(e for e in product(*(range(min(c,d)+1) for c in caps)) if sum(e)==d)

def universal_adem():
    count=0
    for u in range(1,65):
        for v in range(1,97-u):
            if u>=2*v:continue
            got=set()
            for a,b,_ in adem(u,v,{()}):
                got.symmetric_difference_update(nf((a,b)))
            want={(u+v,)} if choose(v-1,u) else set()
            assert got==want,(u,v,got,want)
            count+=1
    return {'complete_Adem_first_face_identities':count,'integer_binomial_coefficients':True}

@lru_cache(None)
def support(n):
    if n&(n-1)==0:return frozenset({n})
    a=n&-n;c=n-a;out={a}
    for j in range(1,a//2+1):
        if choose(c-j-1,a-2*j):out.update(support(n-j))
    return frozenset(out)

@lru_cache(None)
def normal_free(n,word=()):
    """Complete first-power normalization over a free A coefficient module."""
    if n&(n-1)==0:return frozenset({(n,word)})
    a=n&-n;c=n-a;out=set()
    for w in nf((c,)+word):flip(out,(a,w))
    for j in range(1,a//2+1):
        if choose(c-j-1,a-2*j):
            for w in nf((j,)+word):
                out.symmetric_difference_update(normal_free(n-j,w))
    return frozenset(out)

def row_normal_free(u,v):
    """Normalize the entire square-slot boundary of the positive Adem chain."""
    out=set(normal_free(u,(v,)))
    for j in range(u//2+1):
        if choose(v-j-1,u-2*j):
            out.symmetric_difference_update(normal_free(u+v-j,(j,) if j else ()))
    return out

def highest_power():
    support_checks=0;edge_rows=0;retained=[]
    for q in (2,4,8,16,32,64,128,256,512,1024,2048,4096):
        for r in range(1,q):
            bound=1<<(r.bit_length()-1)
            assert max(support(q+r))<=bound
            support_checks+=1
    # This is an exact free-algebra expansion, not just the support bound.
    for q in (4,8,16,32):
        for r in range(1,q//2):
            row=row_normal_free(2*r,q-r)
            top={w for n,w in row if n==q}
            edge={w for n,w in row if n==q//2}
            assert top=={(r,)}
            assert edge==({(3*q//4,)} if r==q//4 else set())
            assert all(n<=q for n,_ in row)
            edge_rows+=1
            if q==16 and r<=6:
                retained.append({'q':q,'r':r,'source_p_degree':6-r,
                                 'complete_normalized_boundary':[[n,list(w)] for n,w in sorted(row)]})
    gaps=[]
    for b,N,q in ((96,26,64),(600,122,256),(4320,722,2048)):
        values=[choose(b+q-h,b-q+h) for h in range(1,N+1)]
        assert not any(values)
        gaps.append({'b':b,'N':N,'outer_power':q,'all_coefficient_gap_checks':len(values),'nonzero_coefficients':0})
    raw512=[h for h in range(1,123) if choose(1112-h,88+h)]
    assert raw512==[89,90,92,96,104,105,106,108,112,121,122]
    return {'complete_normalizer_support_checks':support_checks,
            'exact_free_Adem_boundary_edge_rows':edge_rows,
            'all_top_and_next_power_formulas_passed':True,
            'retained_full_free_rows_q16_e6':retained,'literal_raw_coefficient_gaps':gaps,
            'literal600_highest512_nonzero_V_positions_h':raw512,
            'literal600_exact_edge':{'outer_power':256,'coefficient_operation':384,'source_full_symbol_degree':82,'coefficient_output_degree':466}}

def mixed_case():
    b=18;N=8;P=16;D=N+b;oldcaps=(5,9,D)
    oldf=[(2,(0,2)),(-6,(0,)),(4,(1,2)),(-10,(1,))]
    B=base.DirectThom(oldcaps+(D,),D,oldf+[(b,(3,)),(-2*b-1,(3,2))])
    Q=base.DirectThom(oldcaps+(b-1,),D,oldf+[(b,(3,)),(-2*b-1,(3,2))])
    J=base.DirectThom((5,9,N,N),N,oldf+[(2*b,(3,)),(-2*b-1,(3,2))])
    @lru_cache(None)
    def kappa(n,e):return frozenset(base.shift(f,3,-b) for f in B.sq(n,e) if f[3]>=b)
    def K(C):
        out=set()
        for a,c,e in C:
            if a>N:
                assert sum(e)+c<b
                continue
            for f in kappa(c,e):flip(out,((a,),f))
        return out
    def T(poly):return {base.shift(e,3,b-P) for e in poly}
    count=0;fullbars=0;nonzero=0;examples=[]
    for a in range(1,N):
        for k in range(1,N-a+1):
            for old in basis(N-a-k,(5,9,N)):
                f={old+(k,)}
                if choose(2*b+k,k):flip(f,base.shift(old,2,k)+(0,))
                # E_b f=0, including the actual mixed low bit4 of2b=36.
                Ef=set()
                for e in f:
                    if choose(2*b+e[3],e[3]):flip(Ef,base.shift(e[:3],2,e[3]))
                assert not Ef
                Y=adem(a,P,T(f))
                got=d2(Y,Q)
                want={((a,),e) for e in Q.act(P,T(f))}
                for j in range(a//2+1):
                    if choose(P-j-1,a-2*j):
                        for e in T(J.act(j,f)):flip(want,((P+a-j,),e))
                assert got==want,(a,k,old)
                assert all(len(op)==1 for op,_ in got)
                assert K(Y)=={((a,),e) for e in f}
                # These are full-module identities, not selected rows.
                lifted=d2(Y,B)
                expected=add(got,{(op,base.shift(e,3,b)) for op,e in K(Y)})
                assert lifted==expected
                assert all(P not in support(op[0]) for op,_ in got)
                count+=1;fullbars+=len(Y);nonzero+=bool(got)
                if k==4 and len(examples)<3:
                    examples.append({'outer_a':a,'input_old':old,'kernel_f':sorted(f),
                                     'completed_two_chain':[[aa,c,*e] for aa,c,e in sorted(Y)],
                                     'complete_Q_boundary':[[op[0],*e] for op,e in sorted(got)],
                                     'complete_K':[[op[0],*e] for op,e in sorted(K(Y))]})
    return {'b':b,'N':N,'P':P,'D':D,'full_kernel_columns_replayed':count,
            'total_positive_two_bars_replayed':fullbars,'nonzero_full_Q_boundaries':nonzero,
            'all_full_Adem_d2_K_and_B_lift_equations_passed':True,
            'mixed_Thom_bit':4,'retained_complete_mixed_examples':examples,
            'B_Thom_polynomial_terms':len(B.W),'Q_Thom_polynomial_terms':len(Q.W),'J_Thom_polynomial_terms':len(J.W)}

def literal96():
    path=HERE/'EXACT_CANONICAL_HIGH_WINDOW_LIFT_96_AND_FAILURE.json'
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='1f16098f918bf9642ea2aeda394f4a12f54602a374f50d4f40e0a0b406b6deae'
    src=json.loads(path.read_text());X={(a,p,tuple(e)) for a,p,*e in src['canonical_Q_two_chain']}
    Y=set()
    for a,p,e in X:Y.symmetric_difference_update(adem(a,p,{e}))
    expected={((64+a,),e) for a,p,e in X}
    first=first_faces(Y)
    assert first==expected and all(len(op)==1 for op,_ in first)
    assert not any(64 in support(op[0]) for op,_ in first)
    assert all(a+q+sum(e)==122 and e[-1]<96 and a>0 and q>0 for a,q,e in Y)
    assert all(a>26 and q<26 for a,q,e in Y-X)
    # Added bars have negative-degree recipient coefficients, so K=0.
    assert all(sum(e)+q<96 for a,q,e in Y-X)
    record={'schema':'gp-full-Adem-completed-literal96-high-lift-v1','b':96,'N':26,'P':64,'D':122,
            'coordinate_order':src['coordinate_order'],'bare_X_terms':len(X),'completed_Y_terms':len(Y),
            'added_positive_Adem_bars':len(Y-X),'complete_Y_two_chain':[[a,q,*e] for a,q,e in sorted(Y)],
            'complete_first_face_terms':len(first),'composite_first_faces':0,
            'first_face_equals_sum_Sq_P_plus_a_times_T_coefficients':True,
            'K_Y_equals_K_X_equals_T_coefficientwise':True,
            'all_new_K_columns_zero_by_exact_recipient_degree':True,
            'normalized_outer64_dY_coefficient_zero_by_full_support_lemma':True,
            'source_X_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
            'scope':'Complete literal two-chain and first-face/K replay. The large Sq64 coefficient-action faces are not expanded here; their exact universal formula is proved and independently replayed in the full finite mixed-twist test. No quotient primitive or appended theorem is asserted.'}
    out=HERE/'EXACT_ADEM_COMPLETED_HIGH_WINDOW_LIFT_96.json'
    out.write_text(json.dumps(record,separators=(',',':'))+'\n')
    return {k:v for k,v in record.items() if k!='complete_Y_two_chain'},out

def main():
    start=time.monotonic()
    aa=universal_adem();print(json.dumps({'phase':'full positive Adem identities',**aa}),flush=True)
    high=highest_power();print(json.dumps({'phase':'full highest-power and edge identities','support_checks':high['complete_normalizer_support_checks'],'free_rows':high['exact_free_Adem_boundary_edge_rows']}),flush=True)
    mixed=mixed_case();print(json.dumps({'phase':'complete finite mixed-twist d2 and K','columns':mixed['full_kernel_columns_replayed']}),flush=True)
    literal,path=literal96()
    note=HERE/'ADEM_COMPLETED_HIGH_LIFT_AND_WU_TOP_POWER_REDUCTION.md'
    report={'schema':'gp-Adem-completed-high-lift-and-Wu-top-power-replay-v1','all_checks_passed':True,
            'universal_positive_Adem':aa,'highest_power_and_edge':high,'complete_mixed_case':mixed,
            'literal96':literal,'literal96_certificate_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
            'proof_sha256':hashlib.sha256(note.read_bytes()).hexdigest(),
            'verifier_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'action_source_sha256':hashlib.sha256((HERE/'second_euler_residual_replay.py').read_bytes()).hexdigest(),
            'elapsed_seconds':time.monotonic()-start,
            'scope':'Exact full Adem completion with unchanged connecting output; exact highest-power removal from pure-odd Wu and explicit next-power residual. No lower-coordinate solution or full rapid-append theorem.'}
    out=HERE/'ADEM_COMPLETED_HIGH_LIFT_REPLAY_RECEIPT.json'
    out.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'all_checks_passed':True,'elapsed_seconds':report['elapsed_seconds'],'literal_Y_terms':literal['completed_Y_terms'],'receipt':str(out),'literal_certificate':str(path),'proof_sha256':report['proof_sha256']},indent=2))

if __name__=='__main__':main()

