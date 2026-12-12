#!/usr/bin/env python3
"""Expand exact scalar Theta witnesses, including all actual odd corrections.

Uses a separate binomial convolution for the action and a direct Adem product
reducer.  Each two-cycle is preserved both as a complete-Adem program and as
the fully expanded half/actual two-bar chain.
"""
from functools import lru_cache
from pathlib import Path
import gzip, hashlib, json, sys
from scalar_theta import C, bits, Curvature, Coinvariants, action, head

ROOT=Path(__file__).resolve().parent

def toggle(out,item):
    if item in out:out.remove(item)
    else:out.add(item)

@lru_cache(None)
def direct_action(n,d,j,base_r,den_v,rcap,vcap):
    out=0;h=d-j
    # (1+sr)^(j+base_r) (1+sv)^(h-den_v)
    # times (1+s(r+v))^120.
    for mixed in range(min(n,120)+1):
        if not C(120,mixed):continue
        for u in range(mixed+1):
            if not C(mixed,u):continue
            for rr in range(n-mixed+1):
                vv=n-mixed-rr
                if not C(j+base_r,rr) or not C(h-den_v,vv):continue
                target=j+u+rr
                if target<rcap and d+n-target<vcap:
                    out^=1<<target
    return out

@lru_cache(None)
def product_normal(a,b):
    if not a:return frozenset({(b,)}) if b else frozenset({()})
    if not b:return frozenset({(a,)})
    if a>=2*b:return frozenset({(a,b)})
    return frozenset((a+b-j,j) if j else (a+b,)
                     for j in range(a//2+1) if C(b-j-1,a-2*j))

class Compiler:
    def __init__(self,D):self.D=D

    @lru_cache(None)
    def normalizer_program(self,n,j):
        if n&(n-1)==0:return frozenset()
        a=n&-n;b=n-a;d=self.D-n
        out={(a,b,j)}
        for s in range(1,a//2+1):
            if C(b-s-1,a-2*s):
                for k in bits(head.square(s,d,j)):
                    out.symmetric_difference_update(self.normalizer_program(n-s,k))
        return frozenset(out)

    def compiled_program(self,row):
        a,b,j=row;d=self.D-a-b;out={row}
        for k in bits(head.square(b,d,j)):
            out.symmetric_difference_update(self.normalizer_program(a,k))
        for s in range(a//2+1):
            if C(b-s-1,a-2*s):
                for k in bits(head.square(s,d,j)):
                    out.symmetric_difference_update(self.normalizer_program(a+b-s,k))
        return out

    def expand(self,program,actual=False):
        out=set()
        for a,b,j in program:
            if actual:a*=2;b*=2
            toggle(out,(a,b,j))
            for s in range(1,a//2+1):
                if C(b-s-1,a-2*s):toggle(out,(a+b-s,s,j))
        return out

    def replay(self,chain,actual=False):
        out=set();checked=0
        for a,b,j in chain:
            op=(a+b)//2 if actual else a+b
            assert not actual or (a+b)%2==0
            d=self.D-op
            for word in product_normal(a,b):toggle(out,(word,j))
            if actual and b&1:
                continue
            n=b//2 if actual else b
            got=direct_action(n,d,j,88,177,512,177)
            assert got==head.square(n,d,j)
            checked+=1
            for k in bits(got):toggle(out,((a,),k))
        return out,checked

def main():
    receipts=[]
    cases=[(689,'top_socle',[(1,1,511)],False),
           (689,'degree257',[(2,255,256),(1,256,256)],False)]
    inputpath=ROOT/'SCALAR_THETA_D711_RECEIPT.json'
    q=json.loads(inputpath.read_text())['foundChainCurvatures'][0]
    rows=[tuple(r) for r in q['initialCompleteAdemRows']+q['completionBasisRows']]
    cases.append((711,'F22_generator',rows,True))
    for D,name,rows,compiled in cases:
        cc=Compiler(D);T=Curvature(D);program=set()
        for row in rows:
            program.symmetric_difference_update(cc.compiled_program(row) if compiled else {row})
        half=cc.expand(program);actual=cc.expand(program,True)
        dhalf,ch=cc.replay(half);dactual,ca=cc.replay(actual,True)
        assert not dhalf and not dactual
        th=0
        for a,b,j in half:
            first=direct_action(b,D-a-b,j,600,1201,600,1201)>>512
            term=0
            for k in bits(first):term^=direct_action(a,D-a-512,k,88,177,88,1201)
            term&=(1<<(D-688))-1
            assert term==T.raw(a,b,j)
            th^=term
        ta=0
        for a,b,j in actual:
            if a&1 or b&1:continue
            ta^=T.raw(a//2,b//2,j)
        assert ta==th
        F=Coinvariants(D-689);rem,w=F.reduce(th)
        assert rem
        target_correction=[]
        if name=='F22_generator':
            target=(1<<16)-1  # v7 t15 = v7(r+v)^15
            tr,tw=F.reduce(target)
            assert tr==rem
            target_correction=[F.rows[i] for i in bits(tw)]
        item={'name':name,'D':D,'initialRows':[list(r) for r in rows],
              'compiledNormalizerCompletion':compiled,
              'completeAdemProgram':[list(r) for r in sorted(program)],
              'halfTwoBars':[list(r) for r in sorted(half)],
              'actualTwoBars':[list(r) for r in sorted(actual)],
              'halfBoundaryZero':not dhalf,'actualBoundaryZero':not dactual,
              'independentActionChecks':ch+ca,'halfBarCount':len(half),
              'actualBarCount':len(actual),'actualOddInnerCount':sum(b&1 for a,b,j in actual),
              'curvatureRExponents':list(bits(th)),'coinvariantRExponents':list(bits(rem)),
              'FpositiveHitCorrectionRows':[F.rows[i] for i in bits(w)],
              'v7t15ToNormalFormHitRows':target_correction}
        receipts.append(item)
        print(json.dumps({k:v for k,v in item.items() if k not in ('initialRows','completeAdemProgram','halfTwoBars','actualTwoBars','FpositiveHitCorrectionRows')}),flush=True)
    out={'schema':'gp-independent-exact-scalar-theta-two-cycle-v1','allChecksPassed':True,
         'cases':receipts,'sourceSha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         'producerSha256':hashlib.sha256((ROOT/'scalar_theta.py').read_bytes()).hexdigest(),
         'scope':'Actual full Steenrod two-cycles in the stated scalar head. The F22 case gives the nonzero scalar coinvariant generator. No full old-variable lift or full F33 equality is inferred.'}
    path=ROOT/'EXACT_SCALAR_THETA_TWO_CYCLES.json.gz'
    with gzip.open(path,'wt') as f:json.dump(out,f,separators=(',',':'));f.write('\n')
    print(json.dumps({'path':str(path),'compressedBytes':path.stat().st_size}),flush=True)

if __name__=='__main__':main()
