"""Exact independent checks for the Euler Margolis splitting.

This does not compute full Steenrod Tor. Primitive homology and ordinary
positive-bar homology are deliberately kept separate.
"""
from pathlib import Path
from math import comb
import json,hashlib
HERE=Path(__file__).resolve().parent

def flip(s,x):
    if x in s:s.remove(x)
    else:s.add(x)
def parity(n,k):return int(0<=k<=n and not(k&~n))
def single_homology(q,L,epsilon):
    arrows={e:e+q for e in range(L+1) if (e+epsilon)%2 and e+q<=L}
    images=set(arrows.values())
    return [e for e in range(L+1) if e not in arrows and e not in images]
def conv(a,b,cap=1600):
    out=[0]*min(len(a)+len(b)-1,cap+1)
    for i,x in enumerate(a):
        if not x:continue
        for j,y in enumerate(b[:max(0,len(out)-i)]):
            if y:out[i+j]+=x*y
    return out
def indicator(exponents):
    if not exponents:return [0]
    out=[0]*(max(exponents)+1)
    for e in exponents:out[e]+=1
    return out
def hilbert(q,old):
    h=[1]
    if old:
        for L,epsilon in [(5,0),(9,0),(36,1),(192,1)]:
            h=conv(h,indicator(single_homology(q,L,epsilon)))
    h=conv(h,indicator(list(range(1,q,2))))
    h=conv(h,indicator(list(range(0,q+1,2))))
    return h
def at(h,d):return h[d] if 0<=d<len(h) else 0
def rank(cols):
    piv={}
    for c in cols:
        while c:
            j=c.bit_length()-1
            if j in piv:c^=piv[j]
            else:piv[j]=c;break
    return len(piv)
def degree_basis(d):
    return list(range(max(0,d-722),min(599,d)+1)) if d>=0 else []
def euler_matrix(q,d):
    target=degree_basis(d+q);ids={j:i for i,j in enumerate(target)}
    cols=[]
    for j in degree_basis(d):
        h=d-j;out=set()
        for r in range(q+1):
            if j+r in ids:flip(out,j+r)
        if j%2 and j+q in ids:flip(out,j+q)
        if h%2 and j in ids:flip(out,j)
        cols.append(sum(1<<ids[k] for k in out))
    return cols

def dv_t(q,poly):
    out=set()
    for e,h in poly:
        if not e%2:flip(out,(e+q,h))
        if h%2:flip(out,(e,h+q))
    return out
def mul(poly,by):
    out=set()
    for e,h in poly:
        for f,k in by:flip(out,(e+f,h+k))
    return out
def euler_homotopy(q,poly):
    m=(q+1)//2;L=256;tail={(2*r,2*(44-r)) for r in range(45) if parity(44,r)}
    F={(2*(L-m+1)+e,h) for e,h in tail}
    G={(e,2*(L-m)+h) for e,h in tail}
    hv={(e-1,h) for e,h in poly if e%2}
    ht={(e,h+1) for e,h in poly if not h%2}
    return mul(hv,F)^mul(ht,G)
def main():
    results=[];checks=0
    Euler={(2*j,2*(300-j)) for j in range(301) if parity(300,j)}
    for i in range(9):
        q=(1<<(i+1))-1;a=q+1;m=(q+1)//2
        # Every monomial is in the indicated Koszul ideal.
        assert all(e>=2*(m-1) or h>=2*m for e,h in Euler)
        for e in range(8):
            for h in range(8):
                p={(e,h)}
                lhs=dv_t(q,euler_homotopy(q,p))^euler_homotopy(q,dv_t(q,p))
                assert lhs==mul(p,Euler),(i,e,h)
                checks+=1
        d=721-a;H=hilbert(q,False)
        outcols=euler_matrix(q,d);incols=euler_matrix(q,d-q)
        expected=at(H,d)+at(H,d+q-600)
        observed=len(degree_basis(d))-rank(outcols)-rank(incols)
        assert observed==expected,(i,observed,expected)
        full=hilbert(q,True);d_full=722-a
        results.append({'i':i,'primitive_degree':q,'power_coordinate':a,
          'ylinear_coefficient_degree':d,'ylinear_predicted_homology_dimension':expected,
          'ylinear_direct_matrix_homology_dimension':observed,
          'ylinear_source_dimension':len(degree_basis(d)),
          'full_coefficient_degree':d_full,'unquotiented_full_dimension':at(full,d_full),
          'Euler_connecting_source_degree':d_full+q-600,
          'Euler_connecting_dimension':at(full,d_full+q-600),
          'full_quotient_Margolis_dimension':at(full,d_full)+at(full,d_full+q-600)})
    old_q1={}
    for name,L,epsilon in [('x',5,0),('y',9,0),('z',36,1),('w',192,1)]:
        old_q1[name]=single_homology(3,L,epsilon)
    result={'schema':'gp-euler-margolis-splitting-v1','Euler_half_degree':600,
      'homotopy_identity_monomial_checks':checks,'all_checks_passed':True,
      'old_Q1_factor_homology_exponents':old_q1,'critical_bands':results,
      'scope':'Exact halved Milnor-primitive homology only. No full Steenrod Tor, connecting-image, actual-spectrum, or cofinal conclusion.',
      'verifier_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (HERE/'EULER_MARGOLIS_SPLITTING_RECEIPT.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
