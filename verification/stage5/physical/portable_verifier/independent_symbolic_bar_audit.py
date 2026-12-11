"""Independent rightmost-Adem audit of the recovered positive-bar compiler.

Uses Python integer binomial coefficients, not the producer's bitwise parity
or JavaScript reducer. All vector spaces are over F2. Words act on the left.
"""
from functools import lru_cache
from math import comb
from pathlib import Path
import hashlib,json,time

HERE=Path(__file__).resolve().parent
SOURCE=HERE/'complete_physical_core_data.json'
P=json.loads(SOURCE.read_text())

def parity(n,k):
    return int(0<=k<=n and comb(n,k)%2==1)

def toggle(s,x):
    if x in s:s.remove(x)
    else:s.add(x)

@lru_cache(None)
def reduce(word):
    word=tuple(x for x in word if x)
    position=next((i for i in range(len(word)-2,-1,-1) if word[i]<2*word[i+1]),None)
    if position is None:return frozenset([word])
    a,b=word[position:position+2];out=set()
    for j in range(a//2+1):
        if parity(b-j-1,a-2*j):
            for w in reduce(word[:position]+(a+b-j,j)+word[position+2:]):toggle(out,w)
    return frozenset(out)

def product(left,right):return reduce(left+right)
def power(n):return n>0 and n&(n-1)==0

@lru_cache(None)
def normal(n):
    if power(n):return frozenset([(n,())])
    a=n&-n;b=n-a;out={(a,(b,))}
    for j in range(1,a//2+1):
        if parity(b-j-1,a-2*j):
            for q,w in normal(n-j):
                for v in product(w,(j,)):toggle(out,(q,v))
    return frozenset(out)

def multiply_normal(n,right):
    out=set()
    for q,w in normal(n):
        for v in product(w,right):toggle(out,(q,v))
    return out

def formal_row(a,b):
    out=multiply_normal(a,(b,))
    for j in range(a//2+1):
        if parity(b-j-1,a-2*j):
            for v in multiply_normal(a+b-j,(j,) if j else ()):toggle(out,v)
    return out

@lru_cache(None)
def homotopy(n):
    """Two-bar terms (first positive square, second, coefficient word)."""
    if power(n):return frozenset()
    a=n&-n;b=n-a;out={(a,b,())}
    for j in range(1,a//2+1):
        if parity(b-j-1,a-2*j):
            toggle(out,(n-j,j,()))
            for u,v,w in homotopy(n-j):
                for k in product(w,(j,)):toggle(out,(u,v,k))
    return frozenset(out)

def two_boundary(chain):
    out=set()
    for a,b,c in chain:
        assert a>0 and b>0
        for op in reduce((a,b)):toggle(out,(op,c))
        for coeff in product((b,),c):toggle(out,((a,),coeff))
    return out

def row_homotopy(a,b):
    out={(a,b,())}
    for j in range(1,a//2+1):
        if parity(b-j-1,a-2*j):toggle(out,(a+b-j,j,()))
    for u,v,w in homotopy(a):
        for k in product(w,(b,)):toggle(out,(u,v,k))
    for j in range(a//2+1):
        if parity(b-j-1,a-2*j):
            for u,v,w in homotopy(a+b-j):
                for k in product(w,(j,) if j else ()):toggle(out,(u,v,k))
    return out

start=time.time();normal_results=[];row_results=[]
for n in range(1,123):
    rhs=set()
    for q,w in normal(n):
        for v in product((q,),w):toggle(rhs,v)
    assert rhs==set(reduce((n,))),n
    expected={((n,),())}
    for q,w in normal(n):toggle(expected,((q,),w))
    actual=two_boundary(homotopy(n))
    assert actual==expected,('H',n,actual^expected)
    normal_results.append({'n':n,'normal_terms':len(normal(n)),'positive_two_bar_terms':len(homotopy(n)),'identity':True,'homotopy':True})
for row in P['rowTable']:
    a,b=row['a'],row['b']
    saved={(int(q),tuple(map(int,w.split(','))) if w else ()) for q,words in row['coefficients'].items() for w in words}
    calculated=formal_row(a,b)
    assert calculated==saved,('row coefficients',a,b)
    algebra=set()
    for q,w in saved:
        for v in product((q,),w):toggle(algebra,v)
    assert not algebra,('algebra syzygy',a,b)
    expected={((q,),w) for q,w in saved}
    actual=two_boundary(row_homotopy(a,b))
    assert actual==expected,('positive row homotopy',a,b,actual^expected)
    row_results.append({'a':a,'b':b,'coefficient_terms':len(saved),'positive_two_bar_terms':len(row_homotopy(a,b)),'exact_table':True,'algebra_syzygy':True,'bar_boundary':True})
receipt={'schema':'independent-positive-bar-symbolic-audit-v1','method':'Rightmost Adem reduction; exact Python binomial parity; universal free coefficient words; independent implementation.',
 'source_packet_sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
 'normalizations_checked':len(normal_results),'wall_rows_checked':len(row_results),
 'all_passed':True,'seconds':time.time()-start,'normalizations':normal_results,'wall_rows':row_results,
 'scope':'Proves the universal normalization and every selected family lifts to a positive ordinary two-bar chain. Does not itself replay the physical coefficient vector or establish final nullity.'}
(HERE/'INDEPENDENT_SYMBOLIC_BAR_AUDIT_RECEIPT.json').write_text(json.dumps(receipt,indent=2))
print(json.dumps({k:v for k,v in receipt.items() if k not in ['normalizations','wall_rows']},indent=2))
