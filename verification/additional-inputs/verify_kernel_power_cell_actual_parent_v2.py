#!/usr/bin/env python3
"""Independent literal replay for the new one-target ordinary E_q K lifts.

Uses the frozen original t,v signed-binomial action and the already
accepted E1 actual product/projection routines, with degree and cell-shift
inputs explicit. No producer action or normalizer is imported.
"""
from pathlib import Path
import gzip,hashlib,importlib.util,json,sys,time
HERE=Path(__file__).resolve().parent
BASE=HERE/'verify_kernel_e1_actual_original.py'
BASE_SHA='bd910af126283eef3838dd35046251cf5e90c97e5286410978bdce1b74e32dbc'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha(BASE)==BASE_SHA
spec=importlib.util.spec_from_file_location('accepted_kernel_e1_literal',BASE)
V=importlib.util.module_from_spec(spec);spec.loader.exec_module(V)
A=V.A
EXPECTED={
4:('c6d11f61c2b6f2197e3e53a8fd04ccfb47317f7b1f01df8835503e0054fe8b3d',136031),
8:('1d9f61ee7ec5a1b758649e574a9c1ee12ff71b09895b6f8f680a89a47ae5cc7f',153266),
16:('409b1da82b2406c1c6dd79d4426bd2e0875c827399310c28c06000313364a46b',141166)}

def main(q):
    start=time.time();D=607+q;expected_hash,expected_count=EXPECTED[q]
    payload=HERE/f'KERNEL_E{q}_D{D}_C1_PLUS_C2_ACTUAL_PRIMITIVE.json.gz'
    assert sha(payload)==expected_hash and sha(V.CATALOG)==V.CATALOG_SHA
    assert sha(A.__file__)==V.ARITHMETIC_SHA
    data=json.loads(gzip.decompress(payload.read_bytes()))
    assert data['schema']=='gp-kernel-power-cell-full-actual-single-target-v1'
    assert data['cellDegree']==q and data['halfInternalDegree']==D
    assert data['actualInternalDegree']==2*D and data['targetCatalogMask']==6
    catalog=json.loads(V.CATALOG.read_text());witness=set()
    for i in (1,2):witness.symmetric_difference_update(map(tuple,catalog['basisDuals'][i]['witnessSupport']))
    target=sorted([2*p,1,r,607-p-r] for p,r in witness)
    assert sorted(data['targetActualOneBars'])==target and len(target)==19
    bars=data['actualTwoBars'];assert len(bars)==len(set(map(tuple,bars)))==expected_count
    products={};coefficient_groups={};full_groups={}
    for a,b,cell,r,v in bars:
        assert a>0 and b>0 and cell in (0,1) and 0<=r<512 and 0<=v<177
        assert a+b+2*(q*cell+r+v)==2*D and (a+b)//2<=512
        A.add(full_groups,(a,b,cell),1<<r)
        for word in V.product(a,b):A.add(products,(word,cell),1<<r)
        if b%2==0:
            assert a%2==0;A.add(coefficient_groups,(a,b//2,cell),1<<r)
    assert len(full_groups)==data['groupedCoefficientCount']
    for (a,b,cell),poly in full_groups.items():assert V.pi_r(D-q*cell-(a+b)//2,poly)==0
    boundary={}
    for (word,cell),poly in products.items():
        assert sum(word)%2==0
        A.add(boundary,(word,cell),A.substitute(D-q*cell-sum(word)//2,poly))
    for (a,n,cell),poly in coefficient_groups.items():
        d=D-q*cell-a//2-n;source=A.substitute(d,poly)
        A.add(boundary,((a,),cell),A.action(n,d,source,120))
        if cell==0:A.add(boundary,((a,),1),A.action(n-q,d,source,120))
    expected={};scalar_target={}
    for p,r in witness:
        poly=A.substitute_monomial(607-p,r)
        A.add(expected,((2*p,),1),poly);A.add(scalar_target,p,poly)
    assert boundary==expected and A.differential(607,scalar_target)==0
    assert A.pair_catalog(scalar_target,catalog)==6
    for p,poly in scalar_target.items():
        d=607-p
        if 0<=d-88<512:
            assert not (sum(A.C(88,176-(d-t)) for t in A.bits(poly))%2)
    assert sha(payload)==expected_hash and sha(A.__file__)==V.ARITHMETIC_SHA
    receipt={'schema':'gp-kernel-power-cell-independent-parent-replay-v2',
             'allChecksPassed':True,'cellDegree':q,'halfInternalDegree':D,
             'actualTwoBarsReplayed':len(bars),'oddInnerActualBars':sum(b%2 for a,b,c,r,v in bars),
             'lowerCellActualBars':sum(c==0 for a,b,c,r,v in bars),
             'groupedKernelCoefficientsChecked':len(full_groups),
             'maximumHalfOperationTotal':max((a+b)//2 for a,b,c,r,v in bars),
             'allActualMultiplicationFacesRetained':True,'originalCoefficientActionUsed':True,
             'crossActionIsExactlyLoweredByQ':q,'targetActualOneBarCount':len(target),
             'targetFullCatalogPairingMask':6,'targetCoefficientCycleAndKernelChecked':True,
             'payloadSha256':expected_hash,'independentVerifierSha256':sha(__file__),
             'acceptedE1VerifierSha256':BASE_SHA,'originalArithmeticSha256':V.ARITHMETIC_SHA,
             'catalogSha256':V.CATALOG_SHA,'seconds':time.time()-start,
             'scope':'Full actual positive E_q tensor K transport for c1+c2, with all grouped coefficients in K and half operation totals<=512. No physical higher-old cancellation is inferred without the separate trace theorem and zero-band hypotheses.'}
    p=HERE/f'KERNEL_E{q}_D{D}_INDEPENDENT_PARENT_RECEIPT.json';t=p.with_suffix('.tmp')
    t.write_text(json.dumps(receipt,indent=2)+'\n');t.replace(p)
    print(json.dumps(receipt,indent=2),flush=True)

if __name__=='__main__':main(int(sys.argv[1]))
