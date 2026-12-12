#!/usr/bin/env python3
"""Independent low88 cycle, H512 transport, and complete restricted-kernel rank.

Original integer-binomial actions and full positive multiplication faces;
the added row is safe only by the actual coefficient-module cycle identity.
"""
from pathlib import Path
import json,time,hashlib
from independent_diagonal_rank_replay import Module,add
from independent_w32_seven_layer_replay import square,bits,C
ROOT=Path(__file__).parent;START=time.time();D=600
source=ROOT/'safe256_rank_band/T120_D600_SAFE256_RANK_CERTIFICATE.json';src=json.loads(source.read_text())
dual_source=ROOT/'safe256_rank_band/T120_D600_SAFE256_DUAL_CANDIDATE.json';dual=json.loads(dual_source.read_text())
c=[(32,0),(64,0)]+[(1,j) for j in (6,8,22,24,30,32)]+[(2,j) for j in (7,23,31)]
low_d=0
for n,j in c:low_d^=square(n,88-n,j,120)
assert not low_d
assert all(C(1024+2*r,r)==0 for r in range(1,57))
assert sum(n==32 and j==0 for n,j in c)%2==1
M=Module(D);cut=M.OFF[512];assert cut==src['oneBarCoordinates']==4898
image={};d1=[]
for a in M.powers:
    if a>256:break
    for j in range(min(600,D-a+1)):
        value=square(a,D-a,j,120);d1.append(value);add(value,image)
assert len(image)==src['differentialRank']==600
ker=cut-len(image);assert ker==4298
piv={};rh=hashlib.sha256()
for a,b,j in src['selectedIndependentSafeRows']:
    value=M.row(a,b,j);assert value>>cut==0
    diff=0
    for k in bits(value):diff^=d1[k]
    assert diff==0 and add(value,piv)
    rh.update(f'{a},{b},{j}:{value:x}\n'.encode())
assert len(piv)==4297
H=[];transport=0
for p,j in c:
    a=2*p;b=512-p;H.append((a,b,j));transport^=M.row(a,b,j)
assert transport>>cut==0
assert (transport&int(dual['dualMaskHex'],16)).bit_count()%2==1
check=0
for k in bits(transport):check^=d1[k]
assert check==0
assert add(transport,piv) and len(piv)==ker
out={'schema':'gp-independent-low88-transport-safe600-kernel-v1','exact':True,'lowDegree':88,'lowCycleTerms':c,'lowCycleDifferentialZeroInPhysicalModule':True,'lowFullCocycle':'phi32=[zeta0 t56], all other positive-square functionals zero; coefficient hit binomials binom(1024+2r,r) vanish for1<=r<=56.','lowCocyclePairing':1,'transportPositiveRows':H,'transportNormalizedMaskHex':hex(transport),'transportOuter512CoordinateZero':True,'transportDifferentialZero':True,'transportSafeCandidatePairing':1,'safeDegree':D,'safePowerCoordinates':cut,'restrictedDifferentialRank':len(image),'restrictedKernelDimension':ker,'independentBaseSafeRowRank':4297,'rankWithModuleDependentTransport':len(piv),'completeRestrictedKernelPaid':True,'fullMultiplicationFacesReplayed':True,'sourceCertificateSha256':hashlib.sha256(source.read_bytes()).hexdigest(),'candidateSha256':hashlib.sha256(dual_source.read_bytes()).hexdigest(),'baseSafeRowDigestSha256':rh.hexdigest(),'verifierSha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'referenceActionSha256':hashlib.sha256((ROOT/'independent_w32_seven_layer_replay.py').read_bytes()).hexdigest(),'seconds':time.time()-START,'scope':'Every outer<=256 cycle in diagonal degree600 is paid after adjoining this actual-module H512(c) primitive. Its zero512 coordinate uses the specific degree88 coefficient cycle, so it is not a universally safe primitive and may create higher old-coordinate512 defects after lifting.'}
(ROOT/'INDEPENDENT_LOW88_SAFE600_TRANSPORT_RECEIPT.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k!='transportNormalizedMaskHex'},indent=2),flush=True)
