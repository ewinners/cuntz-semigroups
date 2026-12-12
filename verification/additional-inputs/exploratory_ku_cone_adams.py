"""Exact exploratory Adams-module constraints for the actual CP4 Miller cone.

This is a necessary-condition calculation, not an existence or Hopf-comparison
proof.  All coefficients are integers.  Finite modular inconsistency may yield
a certificate; modular consistency is not claimed to imply an actual cone.
"""
from math import comb
from pathlib import Path
import json
import sys

QMAX, SMAX = 4, 6

def add(a,b):
    c=a.copy()
    for ij,v in b.items():
        c[ij]=c.get(ij,0)+v
        if not c[ij]: del c[ij]
    return c
def scale(a,n): return {ij:n*v for ij,v in a.items() if n*v}
def mul(a,b):
    c={}
    for (i,j),v in a.items():
        for (k,l),w in b.items():
            if i+k<=QMAX and j+l<=SMAX:
                c[i+k,j+l]=c.get((i+k,j+l),0)+v*w
    return {ij:v for ij,v in c.items() if v}
def power(a,n):
    b={(0,0):1}
    for _ in range(n): b=mul(b,a)
    return b
def binom(n,k):
    if n>=0: return comb(n,k) if k<=n else 0
    return (-1)**k*comb(k-n-1,k)
def line(n,var):
    mx=QMAX if var==0 else SMAX
    return {(i,0) if var==0 else (0,i):binom(n,i)
            for i in range(mx+1) if binom(n,i)}
one={(0,0):1}
q={(1,0):1}
s={(0,1):1}
def psi(a,k):
    qk=add(line(k,0),scale(one,-1))
    sk=add(line(k,1),scale(one,-1))
    out={}
    for (i,j),v in a.items():
        out=add(out,scale(mul(power(qk,i),power(sk,j)),v))
    return out

def model(c=3):
    assert c*(c-11)%12==0
    V={(0,0):2,(2,0):-c,(3,0):c,(4,0):c*(c-11)//12}
    V={ij:v for ij,v in V.items() if v}
    Am1=line(-1,1)
    A2m=line(-2,1)
    p2=add(add(one,mul(Am1,V)),A2m)
    rho2=mul(power(add(one,Am1),4),p2)
    p3=add(add(add(add(one,mul(Am1,V)),
                       mul(A2m,add(power(V,2),scale(one,-1)))),
                   mul(line(-3,1),V)),line(-4,1))
    rho3=mul(power(add(add(one,Am1),A2m),4),p3)
    rhoN2=scale(add(one,line(-1,0)),2**7)
    rhoN3=scale(add(add(one,line(-1,0)),line(-2,0)),3**7)
    mats={}
    for k,rho in [(2,rho2),(3,rho3)]:
        sk=add(line(k,1),scale(one,-1))
        cols=[mul(power(sk,j),rho) for j in range(7)]
        mats[k]=[[{(a,0):col.get((a,i),0) for a in range(5)
                    if col.get((a,i),0)}
                   for col in cols] for i in range(7)]
    return V,mats,{2:rhoN2,3:rhoN3}

KEYS=[(k,j,r) for k in [2,3] for j in range(6)
      for r in range(max(0,j-1),5)]
IDX={key:i for i,key in enumerate(KEYS)}

def equations(c):
    V,M,R=model(c)
    n=len(KEYS)
    rows=[]
    labels=[]
    for j in range(7):
        polynomials=[{} for _ in range(n)]
        for key,idx in IDX.items():
            k,i,r=key
            mon={(r,0):1}
            if k==2:
                term=mul(mon,psi(M[3][i][j],2))
                if i==j: term=add(term,scale(mul(R[3],psi(mon,3)),-1))
            else:
                term=scale(mul(mon,psi(M[2][i][j],3)),-1)
                if i==j: term=add(term,mul(R[2],psi(mon,2)))
            polynomials[idx]=term
        for r in range(5):
            row=[p.get((r,0),0) for p in polynomials]
            if any(row):
                rows.append(row); labels.append(f"commute j={j},q={r}")
    return rows,labels

def v2(a,bits):
    if not a: return bits
    return (a & -a).bit_length()-1

def solve_mod(A,b,bits,track=False):
    """Smith-style diagonalization over Z/2**bits, with row witness."""
    mod=1<<bits
    A=[[x%mod for x in row] for row in A]
    b=[x%mod for x in b]
    m,n=len(A),len(A[0])
    U=[[int(i==j) for j in range(m)] for i in range(m)] if track else None
    p=0
    vals=[]
    while p<min(m,n):
        candidates=[(v2(A[i][j],bits),i,j)
                    for i in range(p,m) for j in range(p,n) if A[i][j]]
        if not candidates: break
        v,i,j=min(candidates)
        A[p],A[i]=A[i],A[p]; b[p],b[i]=b[i],b[p]
        if track: U[p],U[i]=U[i],U[p]
        for row in A: row[p],row[j]=row[j],row[p]
        d=1<<v
        odd=A[p][p]//d
        inv=pow(odd,-1,mod)
        A[p]=[(inv*x)%mod for x in A[p]]
        b[p]=inv*b[p]%mod
        if track: U[p]=[(inv*x)%mod for x in U[p]]
        assert A[p][p]==d
        for i in range(p+1,m):
            if not A[i][p]: continue
            assert A[i][p]%d==0
            z=A[i][p]//d
            A[i]=[(a-z*w)%mod for a,w in zip(A[i],A[p])]
            b[i]=(b[i]-z*b[p])%mod
            if track: U[i]=[(a-z*w)%mod for a,w in zip(U[i],U[p])]
        for j in range(p+1,n):
            if not A[p][j]: continue
            assert A[p][j]%d==0
            z=A[p][j]//d
            for i in range(m): A[i][j]=(A[i][j]-z*A[i][p])%mod
        vals.append(v)
        if b[p]%d:
            return {"solvable":False,"pivot":p,"valuation":v,
                    "rhs":b[p],"witness":U[p] if track else None}
        p+=1
    for i in range(p,m):
        if b[i]:
            return {"solvable":False,"zero_row":i,"rhs":b[i],
                    "witness":U[i] if track else None}
    return {"solvable":True,"rank":p,"valuations":vals}

def system(c,Rbit,bits):
    A,labels=equations(c)
    b=[0]*len(A)
    n=len(KEYS); mod=1<<bits
    def row_eq(entries,rhs,label):
        row=[0]*n
        for key,v in entries.items(): row[IDX[key]]=v
        A.append(row); b.append(rhs); labels.append(label)
    # Point element represented by 3 nu_12; e_C = 1/4.
    # Choose lifts whose pullbacks on its cone have h_1=h_2=0.
    for key,val in [((2,0,0),48),((3,0,0),1458),
                    ((2,1,0),0),((3,1,0),0)]:
        row_eq({key:1},val,f"point {key}={val}")
    # Prime congruence; only the corrected square of u0 may contribute.
    for k,j,r in KEYS:
        if k==2 and (j,r)!=(0,4):
            row_eq({(k,j,r):mod//2},0,f"even a2,{j},{r}")
    # Corrected Sq12 functional, for c=3.  This includes 1024 divisibility.
    if Rbit is not None:
        assert c==3
        fac=mod//2048
        row_eq({(2,0,4):1024*fac,(2,5,4):fac,(2,3,2):4*fac},
               1024*Rbit*fac,f"corrected functional={Rbit}")
    return A,b,labels

def main():
    output={"scope":__doc__,"keys":KEYS,"runs":[]}
    for bits in [12,16,20]:
        for val in [0,1]:
            A,b,labels=system(3,val,bits)
            ans=solve_mod(A,b,bits,track=True)
            witness=ans.pop("witness",None)
            rec={"bits":bits,"functional":val,"result":ans}
            if witness is not None:
                rec["witness"]=[(labels[i],v) for i,v in enumerate(witness) if v]
                mod=1<<bits
                row=[sum(witness[i]*A[i][j] for i in range(len(A)))%mod
                     for j in range(len(KEYS))]
                rhs=sum(witness[i]*b[i] for i in range(len(A)))%mod
                rec["certificate_row"]=row
                rec["certificate_rhs"]=rhs
                rec["row_gcd_valuation"]=min([v2(x,bits) for x in row])
            output["runs"].append(rec)
            print(bits,val,ans)
    path=Path(__file__).with_suffix(".json")
    path.write_text(json.dumps(output,indent=2)+"\n")

if __name__=="__main__": main()
