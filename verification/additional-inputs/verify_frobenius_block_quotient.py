"""Original-factor check of the exact w32 block quotient, without solver imports."""
from math import comb
from pathlib import Path
import json,hashlib
HERE=Path(__file__).resolve().parent
def C(n,k):
    if k<0:return 0
    return (comb(k-n-1,k) if n<0 else comb(n,k) if k<=n else 0)&1
def toggle(S,x):
    if x in S:S.remove(x)
    else:S.add(x)
def original(e,m,q):
    out=set()
    for target in range(0,2*m+1,q):
        for j in range(m+1):
            if not C(m,j):continue
            for r in range(j+1):
                if not C(j,r):continue
                a=target-e-r
                if C(e-2*m-1,a):toggle(out,(j+a,target//q,j-r))
    return out
def compressed(k,beta,q):
    out=set()
    for target in range(2*beta+1):
        for j in range(beta+1):
            if not C(beta,j):continue
            for r in range(j+1):
                if not C(j,r):continue
                a=target-k-r
                if C(k-2*beta-1,a):toggle(out,(q*(j+a),target,q*(j-r)))
    return out
def main():
    cases=[]
    for m,q in [(2,2),(4,2),(4,4),(6,2),(8,4),(8,8),(18,2),(96,32)]:
        sources=0;kernel=0;output_terms=0
        for e in range(2*m+1):
            got=original(e,m,q)
            if e%q:
                assert not got,(m,q,e,got);kernel+=1
            else:
                expect=compressed(e//q,m//q,q)
                assert got==expect,(m,q,e,got^expect)
                output_terms+=len(got)
            sources+=1
        Wu={e//q for e in range(0,m+1,q) if C(2*m-e,e)}
        expected={j for j in range(m//q+1) if C(2*(m//q)-j,j)}
        assert Wu==expected
        cases.append({'m':m,'q':q,'projected_layers':2*m//q+1,'all_original_source_exponents':sources,'killed_source_exponents':kernel,'retained_original_action_terms':output_terms,'projected_Wu_support':sorted(Wu)})
    r=original(0,96,32)
    off={(n,h) for n,k,h in r if k==1}
    assert off=={(64,32),(128,96)}
    report={'schema':'gp-frobenius-block-original-factor-replay-v1','cases':cases,'literal_first_offdiagonal':sorted(off),'all_checks_passed':True,'verifier_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'scope':'Exact coefficient-module quotient and all original single-factor squares on every source exponent. External coefficients extend by Cartan; no full-primary nullity follows from the quotient theorem alone.'}
    (HERE/'FROBENIUS_BLOCK_QUOTIENT_REPLAY_RECEIPT.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
