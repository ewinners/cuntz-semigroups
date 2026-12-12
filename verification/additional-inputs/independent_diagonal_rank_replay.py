#!/usr/bin/env python3
"""Independent original-factor replay of complete diagonal Tor1 rank equality.

Shares only the independent integer-binomial action reference, never a producer.
Replays actual positive multiplication faces, checks every row's differential,
and independently computes both ranks in the power-square presentation.
"""
from functools import lru_cache
from pathlib import Path
import sys,json,time,hashlib,gc
from independent_w32_seven_layer_replay import C,bits,square,multiply
ROOT=Path(__file__).parent;CAP=600;POWERS=(1,2,4,8,16,32,64,128,256,512)
def add(v,piv):
    while v:
        p=v.bit_length()-1
        if p in piv:v^=piv[p]
        else:piv[p]=v;return True
    return False
class Module:
    def __init__(self,D):
        self.D=D;self.powers=tuple(p for p in POWERS if p<=D);self.OFF={};self.dim=0
        for p in self.powers:self.OFF[p]=self.dim;self.dim+=min(CAP,D-p+1)
    @lru_cache(200000)
    def norm(self,n,j):
        if n in self.OFF:return 1<<(self.OFF[n]+j)
        a=n&-n;b=n-a;degree=self.D-n;out=square(b,degree,j,120)<<self.OFF[a]
        for r in range(1,a//2+1):
            if C(b-r-1,a-2*r):
                for k in bits(square(r,degree,j,120)):out^=self.norm(n-r,k)
        return out
    def np(self,n,p):
        if n in self.OFF:return p<<self.OFF[n]
        out=0
        for j in bits(p):out^=self.norm(n,j)
        return out
    def row(self,a,b,j):
        bars={(a,b)}
        for r in range(1,a//2+1):
            if C(b-r-1,a-2*r):bars.symmetric_difference_update({(a+b-r,r)})
        products=set();out=0
        for u,v in bars:
            products.symmetric_difference_update(multiply(u,v))
            out^=self.np(u,square(v,self.D-a-b,j,120))
        assert all(len(w)==1 for w in products)
        for (n,) in products:out^=self.norm(n,j)
        return out

def replay(path):
    start=time.time();source=Path(path);src=json.loads(source.read_text());D=src['degree'];M=Module(D)
    assert M.dim==src['oneBarCoordinates'];d1=[];image={};dhash=hashlib.sha256()
    for a in M.powers:
        for j in range(min(CAP,D-a+1)):
            value=square(a,D-a,j,120);d1.append(value);add(value,image)
            dhash.update(f'{a},{j}:{value:x}\n'.encode())
    assert len(image)==src['differentialRank'];kernel=M.dim-len(image)
    assert kernel==src['kernelDimension']
    print(json.dumps({'stage':'differential','degree':D,'rank':len(image),'kernel':kernel,'seconds':time.time()-start}),flush=True)
    boundaries={};rhash=hashlib.sha256();rows=src['selectedIndependentPositiveRows']
    for index,(a,b,j) in enumerate(rows):
        value=M.row(a,b,j);check=0
        for k in bits(value):check^=d1[k]
        assert check==0,(D,index,a,b,j,hex(check))
        assert add(value,boundaries),(D,index,a,b,j,'Dependent selected row')
        rhash.update(f'{a},{b},{j}:{value:x}\n'.encode())
    assert len(boundaries)==src['positiveBoundaryRank']
    assert len(boundaries)<=kernel
    exact_zero=len(boundaries)==kernel
    assert exact_zero==src['H1ZeroProved']
    out={'schema':'gp-diagonal-T120-independent-complete-rank-replay-v1','degree':D,'exact':True,'oneBarCoordinates':M.dim,'coefficientCoordinates':min(CAP,D+1),'differentialRank':len(image),'kernelDimension':kernel,'independentPositiveBoundaryRank':len(boundaries),'H1ZeroProved':exact_zero,'H1DimensionUpperBound':kernel-len(boundaries),'allPositiveRowsDifferentialZero':True,'allSelectedRowsIndependent':True,'fullMultiplicationFacesReplayed':True,'actionMethod':'Original rational-factor integer binomials; no producer imports.','differentialColumnDigestSha256':dhash.hexdigest(),'positiveBoundaryColumnDigestSha256':rhash.hexdigest(),'sourceCertificateSha256':hashlib.sha256(source.read_bytes()).hexdigest(),'referenceActionSha256':hashlib.sha256((ROOT/'independent_w32_seven_layer_replay.py').read_bytes()).hexdigest(),'verifierSha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'seconds':time.time()-start,'scope':('Complete rank equality proves full ordinary Tor1 zero in this exact diagonal module and degree.' if exact_zero else 'The independently verified positive boundary rank gives the stated upper bound on full ordinary Tor1 dimension; a nonzero rank gap alone does not prove nonvanishing.')+' No assertion about other degrees or unverified filtration extensions.'}
    target=ROOT/'diagonal_rank_band'/f'T120_D{D}_INDEPENDENT_RANK_RECEIPT.json';target.parent.mkdir(exist_ok=True);target.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2),flush=True)
    M.norm.cache_clear();square.cache_clear();gc.collect()

if __name__=='__main__':
    args=sys.argv[1:] or [str(ROOT/'TWO_VARIABLE_KERNEL_RANK_PROBE.json')]
    for path in args:replay(path)
