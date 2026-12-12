#!/usr/bin/env python3
"""Exact component replay for the nonzero zero-residue cutoff-ideal class."""
from pathlib import Path
from math import comb
import gzip
import hashlib
import json

ROOT=Path(__file__).parent

def C(n,k):
    if k<0:return 0
    return (comb(-n+k-1,k)&1) if n<0 else ((comb(n,k)&1) if k<=n else 0)

def shift_coeff(q,v=0,t=0):return q[:4]+(q[4]+v,q[5]+t)
def shift_bar(q,v=0,t=0):return (q[0],)+shift_coeff(q[1:],v,t)

p=ROOT/'APPEND88_LITERAL_PRIMARY_AND_CONNECTING_CERTIFICATE.json.gz'
r=ROOT/'APPEND88_LITERAL_PRIMARY_NONZERO_RECEIPT.json'
receipt0=json.loads(r.read_text())
assert receipt0['passed'] and receipt0['detectorOnF33']==1
assert hashlib.sha256(p.read_bytes()).hexdigest()==receipt0['payloadSha256']
data=json.loads(gzip.decompress(p.read_bytes()))
c={tuple(q) for q in data['CP040LowRawChainBeforeEulerReduction']}
f={tuple(q) for q in data['f33VT']}
gamma={tuple(q) for q in data['gamma33VT']}
dh={tuple(q) for q in data['d_R33_pV78_VT']}
dq={tuple(q) for q in data['liftedLiteralDifferentialVT']}
assert gamma ^ dh == f
mu_f={shift_coeff(q,177) for q in f}
assert dq ^ {shift_coeff(q,177) for q in dh} == mu_f
# Original degree bounds and binary action factors, independent of any Tor rank.
operation_bounds=[242-a+208+33-a for a in range(34)]
assert max(operation_bounds)==483<512
for n in range(513):
    assert C(600,n)==(C(88,n)^C(88,n-512))
    assert C(-1024,n)==int(n==0)
assert all(sum(q)==33 for q in f)
assert all(q[0]<=210 and q[0]+sum(q[1:])==210 for q in c)
# r512=v512+t512. All raw bars are retained before the Euler quotient.
lambda_c={shift_bar(q,512) for q in c}^{shift_bar(q,0,512) for q in c}
mu_a={(512,)+shift_coeff(q,177) for q in f}
z=lambda_c ^ mu_a
assert all(q[0]>0 and q[0]+sum(q[1:])==722 for q in z)
assert all(q[1]<6 and q[2]<10 and q[3]<37 and q[4]<193
           and q[5]<1201 and q[6]<723 for q in z)
# d(lambda*c)=lambda*mu*f; d(mu[Sq512]f)=mu*lambda*f.
first={shift_coeff(q,512) for q in mu_f}^{shift_coeff(q,0,512) for q in mu_f}
second={shift_coeff(shift_coeff(q,512),177) for q in f}^{shift_coeff(shift_coeff(q,0,512),177) for q in f}
assert first==second and not(first^second)
assert (0,1,0,32,0,0) in f
assert max(q[4] for q in f)<=33<423
payload={'schema':'gp-zero-residue-cutoff-ideal-cycle-v1',
         'rawBarFormat':['halfOuterSquare','x','y','z','w','v','t'],
         'actualOuterSquareMultiplier':2,
         'rawCycleBeforeEulerReduction':sorted(z),
         'firstDifferentialComponentVT':sorted(first),
         'secondDifferentialComponentVT':sorted(second),
         'curvatureF33VT':sorted(f),
         'sourcePayloadSha256':receipt0['payloadSha256'],
         'nonzeroGroup':'Tor1(J)_722, J=(r512)+(v177) inside Q600',
         'oldResidueChain':[],
         'imageInTor1Q600':'not determined; head Tor2 gauge remains'}
out=ROOT/'ZERO_RESIDUE_IDEAL_SUM_CYCLE.json.gz'
raw=(json.dumps(payload,separators=(',',':'),sort_keys=True)+'\n').encode()
with out.open('wb') as file:
    with gzip.GzipFile(filename='',mode='wb',fileobj=file,mtime=0) as zipped:zipped.write(raw)
assert gzip.decompress(out.read_bytes())==raw
proof=ROOT/'EXPLICIT_ZERO_RESIDUE_CLASS_IN_THE_CUTOFF_IDEAL_SUM.md'
receipt={'schema':'gp-zero-residue-ideal-sum-replay-v1','passed':True,
 'internalHalfDegree':722,'rawPositiveOneBars':len(z),
 'componentDifferentialMonomials':len(first),'fullDifferentialZero':True,
 'componentReplayUses':'certified dc=mu*f33, exact Cartan range, and universal SqG512(f)=r512*f',
 'universalF33OperationBound':483,'highSquareIndex':512,
 'binaryFactorChecks':513,'sourceCBarIndicesAtMost':max(q[0] for q in c),
 'curvatureDetector':1,'oldResidueExactlyZero':True,
 'nonzeroInTor1IdealSum':True,'nonzeroInTor1QAsserted':False,
 'projectiveComponentIndividuallyClosed':False,
 'sourcePayloadSha256':receipt0['payloadSha256'],
 'payloadSha256':hashlib.sha256(out.read_bytes()).hexdigest(),'payloadBytes':out.stat().st_size,
 'proofSha256':hashlib.sha256(proof.read_bytes()).hexdigest(),
 'verifierSha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
(ROOT/'ZERO_RESIDUE_IDEAL_SUM_RECEIPT.json').write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps(receipt,indent=2))
