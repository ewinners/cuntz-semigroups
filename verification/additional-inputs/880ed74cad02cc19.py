from itertools import product
from functools import reduce
from math import gcd

basis = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
def det(rows):
    (a,b,c),(d,e,f),(g,h,i) = rows
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
for i,j,e,f in product(range(4), range(4), (-1,1), (-1,1)):
    matrix = [(1,1,-1,1),
              tuple(x-e*y for x,y in zip((1,-1,0,0),basis[i])),
              tuple(x-f*y for x,y in zip((0,0,1,1),basis[j]))]
    v = [(-1)**k*det([row[:k]+row[k+1:] for row in matrix]) for k in range(4)]
    g = reduce(gcd,v,0)
    assert g in (1,2,3)
    a,b,c,d = [x//g for x in v]
    q = abs(a*b-c*d)
    assert q in (0,1,2,4,10,13)
    if q == 0:
        assert 0 in (a,b,c,d) or len({abs(x) for x in (a,b,c,d)}) < 4
