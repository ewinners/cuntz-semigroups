"""Independent transpose tables and full proper-Adem tests for Baer audit.

This uses original-coordinate signed-binomial preimage sums, not the forward
action/normalizer used to find candidate cochains.
"""
from functools import lru_cache
from math import comb

def C(a,b):
    if b<0:return 0
    if a<0:return comb(b-a-1,b)&1
    return comb(a,b)&1 if b<=a else 0

@lru_cache(None)
def tpre(p,selector):return tuple(j for j in range(p+1) if C(j+selector,p-j))

@lru_cache(None)
def vpre(q):return tuple(h for h in range(q+1) if C(h-177,q-h))

MIXED=tuple((c,w) for c in range(89) if C(88,c) for w in range(c+1) if C(c,w))

def transpose(table,D,selector=120,shift=0):
    """Transpose every single-square coefficient mask against all inputs.

    shift=4 means the scalar dual is first precomposed with multiplication t^4;
    this is precisely the Baer off-diagonal contribution when selector=116.
    """
    result={}
    for outer,raw in table.items():
        outer=int(outer);mask=int(raw,16) if isinstance(raw,str) else raw
        degree=D-outer-shift
        mask >>= shift
        if not mask or degree<0:continue
        out={};temp=mask
        while temp:
            z=temp&-temp;p=z.bit_length()-1;temp^=z;q=degree-p
            assert 0<=p<512 and 0<=q<177
            for c,w in MIXED:
                pp,qq=p-w,q-c+w
                if pp<0 or qq<0:continue
                for j in tpre(pp,selector):
                    for h in vpre(qq):
                        e=j+h
                        out[e]=out.get(e,0)^(1<<j)
        out={e:v for e,v in out.items() if v}
        assert out.get(degree,0)==mask
        result[outer]=out
    return result

def check_relations(D,lower,upper_cross=None):
    upper_cross=upper_cross or {}
    pairs=cases=0;first_failures=[]
    for a in range(1,D):
        for b in range(1,D-a+1):
            if a>=2*b:continue
            e=D-a-b
            val=lower.get(a,{}).get(e,0)^upper_cross.get(a,{}).get(e,0)
            for j in range(a//2+1):
                if C(b-j-1,a-2*j):
                    out=a+b-j
                    val ^= lower.get(out,{}).get(e,0)^upper_cross.get(out,{}).get(e,0)
            if val and len(first_failures)<5:
                first_failures.append({'half_a':a,'half_b':b,'coefficient_degree':e,'residual_t_mask_hex':hex(val)})
            pairs+=1;cases+=min(511,e)-max(0,e-176)+1
    return {'all_pairs_pass':not first_failures,'proper_pairs':pairs,'coefficient_cases':cases,'first_failures':first_failures}
