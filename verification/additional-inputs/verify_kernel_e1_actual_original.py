#!/usr/bin/env python3
"""Independent original-factor full actual E1 tensor-kernel primitive replay."""
from pathlib import Path
from functools import lru_cache
import gzip,hashlib,importlib.util,json,sys,time

HERE=Path(__file__).resolve().parent
OLD=HERE
sys.path.insert(0,str(OLD))
import original_scalar_tv_integer_v2 as A
SOURCE=HERE
PAYLOAD=SOURCE/'KERNEL_E1_D608_C1_PLUS_C2_ACTUAL_PRIMITIVE.json.gz'
EXPECTED='764b7ab00af60183a0706ef2666b9960f70a3a6b5a81f92acfe09fc82d9c9f05'
CATALOG=HERE/'COMMON_HEAD_D607_COMPLETE_CATALOG.json'
CATALOG_SHA='d46359d1f89df04b564f3a4fa78961fcc1f450f0c2e68721aba988a8a1b5eaa0'
ARITHMETIC_SHA='774d5e0091e386be5fc963c7fa1a077c3a2f731a3370d0fa39d8f91fb3b87548'
D=608
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
@lru_cache(None)
def product(a,b):
    assert a>0 and b>0
    if a>=2*b:return ((a,b),)
    return tuple((a+b-j,j) if j else (a+b,)
                 for j in range(a//2+1) if A.C(b-j-1,a-2*j))

def pi_r(d,poly):
    if not 0<=d-88<512:return 0
    result=0
    for r in A.bits(poly):result^=A.C(r+88,176-(d-r))
    return result

def main():
    start=time.time()
    assert sha(PAYLOAD)==EXPECTED and sha(CATALOG)==CATALOG_SHA
    assert sha(A.__file__)==ARITHMETIC_SHA
    data=json.loads(gzip.decompress(PAYLOAD.read_bytes()))
    assert data['schema']=='gp-kernel-power-cell-full-actual-single-target-v1'
    assert data['cellDegree']==1 and data['halfInternalDegree']==608
    assert data['actualInternalDegree']==1216 and data['targetCatalogMask']==6
    assert data['catalogSha256']==CATALOG_SHA
    catalog=json.loads(CATALOG.read_text());witness=set()
    for i in (1,2):witness.symmetric_difference_update(map(tuple,catalog['basisDuals'][i]['witnessSupport']))
    target=sorted([2*p,1,r,607-p-r] for p,r in witness)
    assert sorted(data['targetActualOneBars'])==target and len(target)==19
    bars=data['actualTwoBars'];assert len(bars)==len(set(map(tuple,bars)))==63528
    products={};coefficient_groups={};full_groups={}
    for a,b,cell,r,v in bars:
        assert a>0 and b>0 and cell in (0,1)
        assert 0<=r<512 and 0<=v<177
        assert a+b+2*(cell+r+v)==1216 and (a+b)//2<=512
        A.add(full_groups,(a,b,cell),1<<r)
        for word in product(a,b):A.add(products,(word,cell),1<<r)
        if b%2==0:
            assert a%2==0
            A.add(coefficient_groups,(a,b//2,cell),1<<r)
    assert len(full_groups)==data['groupedCoefficientCount']==3068
    for (a,b,cell),poly in full_groups.items():
        assert pi_r(D-cell-(a+b)//2,poly)==0
    boundary={}
    for (word,cell),poly in products.items():
        assert sum(word)%2==0
        A.add(boundary,(word,cell),A.substitute(D-cell-sum(word)//2,poly))
    for (a,n,cell),poly in coefficient_groups.items():
        d=D-cell-a//2-n;source=A.substitute(d,poly)
        A.add(boundary,((a,),cell),A.action(n,d,source,120))
        if cell==0:A.add(boundary,((a,),1),A.action(n-1,d,source,120))
    expected={};target_differential=0;scalar_target={}
    for p,r in witness:
        d=607-p;poly=A.substitute_monomial(d,r)
        A.add(expected,((2*p,),1),poly);A.add(scalar_target,p,poly)
        target_differential^=A.action(p,d,poly,120)
    assert target_differential==0 and boundary==expected
    for p,poly in scalar_target.items():
        # Kernel extraction is evaluated directly in t,v coordinates here.
        d=607-p;value=0
        if 0<=d-88<512:
            for t in A.bits(poly):value^=A.C(88,176-(d-t))
        assert value==0
    assert A.pair_catalog(scalar_target,catalog)==6
    assert sha(PAYLOAD)==EXPECTED and sha(A.__file__)==ARITHMETIC_SHA
    receipt={'schema':'gp-kernel-E1-independent-full-actual-replay-v1',
             'allChecksPassed':True,'halfInternalDegree':D,'cellDegree':1,
             'actualTwoBarsReplayed':len(bars),'oddInnerActualBars':sum(b%2 for a,b,c,r,v in bars),
             'lowerCellActualBars':sum(c==0 for a,b,c,r,v in bars),
             'groupedCoefficientsIndependentlyCheckedInKernel':len(full_groups),
             'maxHalfOperationTotal':max((a+b)//2 for a,b,c,r,v in bars),
             'literalTargetActualOneBars':target,'targetCatalogPairingMask':6,
             'targetCycleAndKernelConditions':True,'fullActualMultiplicationFaces':True,
             'ordinaryCrossActionRetained':True,'payloadSha256':EXPECTED,
             'catalogSha256':CATALOG_SHA,'independentOriginalArithmeticSha256':ARITHMETIC_SHA,
             'independentVerifierSha256':sha(__file__),'seconds':time.time()-start,
             'scope':'Full actual positive primitive of upper c1+c2 in ordinary E1 tensor scalar K. All grouped coefficients are in K. Physical higher-old transport and residual nullity remain separate.'}
    out=HERE.parents[1]/'build'/'auxiliary'/'KERNEL_E1_D608_C1_PLUS_C2_INDEPENDENT_ACTUAL_RECEIPT.json'
    out.parent.mkdir(parents=True,exist_ok=True)
    assert not out.exists();out.write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2),flush=True)

if __name__=='__main__':main()
