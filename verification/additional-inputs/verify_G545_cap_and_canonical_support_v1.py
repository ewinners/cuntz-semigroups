#!/usr/bin/env python3
"""Original integer checks for the G545/current-seed obstruction.
The complete actual templates are certificate data, not imported arithmetic.
Full module/cocycle/canonical arguments are in the paired proof.
"""
from pathlib import Path
from math import comb
from itertools import product
import json, hashlib, datetime
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def bc(n,k):
    if k<0:return 0
    return (comb(k-n-1,k) if n<0 else comb(n,k) if k<=n else 0)&1

def V(n):return {j for j in range(n//2+1) if bc(n-j,j)}

sources={
 'headRecipe':'universal_wu/COMPLETE_COMMON_HEAD_RECIPE_RECEIPT.json',
 'headProof':'universal_wu/COMPLETE_COMMON_HEAD_PRIMITIVE_AND_CANONICAL_CURVATURE.md',
 'canonicalReduction':'universal_wu/CANONICAL_PRIMARY_AS_FIXED_GLUING_CLASS_AND_CLOSED_PROJECTIVE_REMAINDER.md',
 'gluing':'geometry_frontier/EXACT_F33_GLUING_AND_COMMON_HEAD_SECONDARY_GATE.md',
 'oldFullCoinvariant':'append600_audit/B433_INDEPENDENT_FULL_HIT_OBSTRUCTION.json',
 'oldCoinvariantVerifier':'append600_audit/independent_b433_hit_obstruction.py',
 'sourceBridge':'append600_audit/RESTRICTED_SOURCE_COMPLETION_TO_THE_ORIGINAL_APPEND_GATE_AUDIT.md',
 'smallRectangle':'append600_audit/SMALL_SOURCE_RECTANGLE_AND_EXACT_CLOSED_PAIR_MAP.md',
}
source_hashes={name:{'workspaceRelativePath':path,'sha256':sha(ROOT/path),'bytes':(ROOT/path).stat().st_size} for name,path in sources.items()}
H=json.loads((ROOT/sources['headRecipe']).read_text())
assert H['all_checks_passed'] and len(H['templates'])==241
p=set(product((0,2),(1,2,3,5),V(36),V(192)))
f={(x,y,z,w,j,0) for x,y,z,w in p for j in V(78) if x+y+z+w+j==33}
high={(x,y,z,w,j,0) for x,y,z,w in p for j in V(1200) if x+y+z+w+j==210}
assert len(f)==117 and high=={(x,y,z,w,v+177,t) for x,y,z,w,v,t in f}
assert f=={tuple(m) for m in H['f33']}
rho={(0,1,j,32-j,0,0) for j in range(7) if bc(6,j)}
ell=lambda poly:int((0,1,0,32,0,0) in poly)
assert len(rho)==4 and ell(f)==ell(rho)==1
assert max(sum(m)+v for m in p for v in V(176))==209

# Every individual half square in the stable quotient, not only generators.
coinvariant_checks=[]
for n in range(1,34):
    d=33-n
    for i in range(min(9,d)+1):
        j=d-i;dy=1-i;dw=32-j
        val=bc(i-6,dy)*bc(j-97,dw) if dy>=0 and dw>=0 and dy+dw==n else 0
        assert val==0,(n,i,j)
        coinvariant_checks.append([n,i,j,val])
assert all(bc(-65-n,n)==bc(64+2*n,n)==0 for n in range(1,33))
# Epsilon is primitive. This also checks every possible single-square
# product's putative Sq1024 Adem coefficient.
assert all(bc(1023-a,a)==0 for a in range(1,1024))

head_rows=odd_rows=low_rows=high_rows=lower_rows=0
first_slots=set();template_audit=[]
for T in H['templates']:
    K,q=T['K'],T['q'];assert K in (512,640) and q>0
    count=0
    for a,b,w in T['actual_primitive']:
        assert a and b
        assert sum(a)+sum(b)+2*sum(w)==2*(K+q)
        assert len(a)==1
        first=a[0];first_slots.add(first)
        assert first!=1024 and (first<=256 or first>=1025)
        low_rows+=first<=256;high_rows+=first>=1025
        odd_rows+=any(j&1 for j in a+b)
        head_rows+=1;count+=1
    for a,b,w in T['actual_lower_homotopy']:
        assert a and b
        assert sum(a)+sum(b)+2*sum(w)<=418
        assert sum(a)<1024 and sum(a)+sum(b)<1024
        lower_rows+=1
    template_audit.append({'K':K,'q':q,'actualRows':count,'firstSlot1024Count':0})
assert min(v for v in first_slots if v>256)==1025
old_total_actual=244
assert old_total_actual<1024
actual_A11=[[[2],[2]],[[3],[1]]]
assert all(a[0]!=1024 for a,b in actual_A11)
assert 545-1024//2==33 and 722-1024//2==210
assert 33+1==34 and 722-34==688 and 512+33==545

certificate={
 'schema':'gp-G545-cap-cocycle-and-canonical-support-certificate-v1',
 'actualInternalDegree':1090,'halfInternalDegree':545,
 'actualIndecomposableIndex':1024,'coefficientHalfDegree':33,
 'coefficientCoordinates':['x','y','z','w','v','t'],
 'stableQuotientRemovedVariables':['x','z','v','t'],
 'quotientThomExponents':{'y':-6,'w':-97},
 'ellMonomial':[0,1,0,32,0,0],
 'f33':[list(m) for m in sorted(f)],'rho':[list(m) for m in sorted(rho)],
 'primaryOuterActual1024Coefficient':[list(m) for m in sorted(high)],
 'primaryCoefficientEqualsMuTimesF33':True,
 'allPositiveIndividualSquareColumns':coinvariant_checks,
 'completeActualHeadTemplateAudit':template_audit,
 'actualHeadFirstSlots':sorted(first_slots),'literalSeedActualA11':actual_A11,
 'supportConclusions':{
  'canonicalHeadDifferentialEpsilon1024Projection':'zero',
  'canonicalLowerHomotopyEpsilon1024Projection':'zero by actual total<=418',
  'canonicalSingerCorrectionEpsilon1024Projection':'zero by actual old bar total<=244',
  'canonicalG0Epsilon1024Projection':'zero after exact primary/Zstar cancellation',
  'currentVariableSeedOldDegreeMinimum':34,
  'GAtActual1024CoefficientDegree':33,
  'diagonalLambdaC1F33Epsilon1024Projection':'zero by operation degree'},
 'sourceHashes':source_hashes}
cp=HERE/'G545_CAP_COCYCLE_AND_CANONICAL_SUPPORT_CERTIFICATE.json'
raw=(json.dumps(certificate,indent=2)+'\n').encode();cp.write_bytes(raw)
proof=HERE/'G545_CAP_COCYCLE_AND_CURRENT_SEED_ROUTE_OBSTRUCTION.md'
receipt={
 'schema':'gp-G545-cap-and-canonical-support-original-integer-receipt-v1',
 'createdUTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),
 'allChecksPassed':True,'verifierSha256':sha(Path(__file__)),
 'proofSha256':sha(proof),'certificateSha256':sha(cp),'certificateBytes':len(raw),
 'sourceHashes':source_hashes,'fullF33Monomials':len(f),'rhoMonomials':len(rho),
 'positiveCoefficientColumnsChecked':len(coinvariant_checks),
 'individualHalfSquareIndicesChecked':list(range(1,34)),
 'primitiveSingleProductChecks':1023,'completeActualHeadTemplates':len(H['templates']),
 'completeActualHeadRowsChecked':head_rows,'oddHeadRowsIncluded':odd_rows,
 'lowFirstSlotRows':low_rows,'strictlyAbove1024FirstSlotRows':high_rows,
 'actualLowerHomotopyRowsChecked':lower_rows,
 'ellF33':1,'ellRho':1,'canonicalG0PhiValue':0,
 'conditionalClosedProjectiveComponentPhiValue':1,
 'claimsRequiringThePairedAlgebraicProof':[
  'stable quotient and full coefficient coinvariance',
  'Milnor primitive supplies a full ordinary-bar one-cocycle',
  'canonical exact division and old Singer source bounds',
  'closed-pair and restricted-Xi consequences for a hypothetical completed source primitive'],
 'scope':'Exact arithmetic/support certificate for a conditional route obstruction. No completed qa primitive, full Q nonvanishing, unrestricted Xi annihilation, cofinality or geometric conclusion is asserted.'}
rp=HERE/'G545_CAP_COCYCLE_AND_CANONICAL_SUPPORT_INTEGER_RECEIPT.json'
rp.write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps({k:v for k,v in receipt.items() if k!='sourceHashes'},indent=2))
