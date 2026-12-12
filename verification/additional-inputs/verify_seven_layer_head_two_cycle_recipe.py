#!/usr/bin/env python3
"""Audit and retain the exact Y7 head Tor2 cycle recipe and its scope."""
from pathlib import Path
from math import comb
import gzip,hashlib,json

ROOT=Path(__file__).parent
APP=ROOT.parent/'append600_audit'
UNI=ROOT.parent/'universal_wu'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def C(n,k):
    if k<0:return 0
    return (comb(-n+k-1,k)&1) if n<0 else ((comb(n,k)&1) if k<=n else 0)
def V(n):return {j for j in range(n//2+1) if C(n-j,j)}
def project(poly):
    out=set()
    for x,y,z,w,v,t in poly:
        if x==z==0 and y==1 and w%32==0:
            q=(w,v,t)
            if q in out:out.remove(q)
            else:out.add(q)
    return out

cert_path=APP/'W32_SEVEN_LAYER_LIFT_CERTIFICATE.json'
ind_path=APP/'W32_SEVEN_LAYER_INDEPENDENT_BAR_RECEIPT.json'
cert=json.loads(cert_path.read_text());ind=json.loads(ind_path.read_text())
assert ind['exact'] and ind['fullMultiplicationFacesReplayed']
assert ind['sourceCertificateSha256']==sha(cert_path)
assert ind['verifierSha256']==sha(APP/'independent_w32_seven_layer_replay.py')
assert cert['degree']==ind['degree']==721
assert cert['layers']==list(range(7)) and cert['layerDegrees']==list(range(0,193,32))
rows=cert['positiveRows'];assert len(rows)==ind['groupedPositiveRows']==206
monomial_rows=0
for row in rows:
    layer,a,b=row['layer'],row['outer'],row['inner']
    assert 0<=layer<=6 and 0<a<2*b
    bits=int(row['coefficientMaskHex'],16)
    while bits:
        bit=bits&-bits;j=bit.bit_length()-1;bits^=bit
        t=721-a-b-32*layer-j
        assert 0<=j<600 and 0<=t<723
        monomial_rows+=1
assert monomial_rows==ind['monomialPositiveRows']==14027
head_path=UNI/'COMPLETE_COMMON_HEAD_RECIPE_RECEIPT.json'
head=json.loads(head_path.read_text())
head_ind_path=ROOT/'INDEPENDENT_COMPLETE_COMMON_HEAD_RECEIPT.json'
head_ind=json.loads(head_ind_path.read_text())
assert head_ind['passed'] and head_ind['producerPayloadSha256']==sha(head_path)
small={k:project(v) for k,v in head['polynomial_pieces'].items()}
assert small['core']=={(w,v,0) for w in (0,32) for v in V(48)}
assert small['w_tail']=={(96,v,0) for v in V(176)}
assert small['v_tail']=={(w,v+49,0) for w in (0,32) for v in V(78)}
assert small['core']^small['w_tail']^small['v_tail']=={(w,v,0) for w in (0,32,96) for v in V(176)}
low_path=ROOT/'APPEND88_LITERAL_PRIMARY_AND_CONNECTING_CERTIFICATE.json.gz'
low=json.loads(gzip.decompress(low_path.read_bytes()))
f7=project(low['f33VT'])
assert f7=={(0,32,0),(32,0,0)}
assert all(C(-65-a,a)==0 for a in range(1,33))
assert all(722-s>=608 for s in range(0,115)) and 722-115==607
inputs=[cert_path,ind_path,APP/'independent_w32_seven_layer_replay.py',
        head_path,UNI/'verify_complete_common_head_recipe.py',head_ind_path,
        low_path,ROOT/'APPEND88_LITERAL_PRIMARY_NONZERO_RECEIPT.json']
recipe={'schema':'gp-seven-layer-head-tor2-cycle-recipe-v1','verified':True,
 'degreeAfterYExtraction':721,'degreeBeforeYExtraction':722,
 'actualDegreeAfterYExtraction':1442,'actualDegreeBeforeYExtraction':1444,
 'quotient':{'setToZero':['x','z','y^2'],'extractFactor':'y',
             'retainedWExponents':[0,32,64,96,128,160,192],
             'sourceEulerCap':600,'fullAuxiliaryCap':723,
             'headCutoffs':['r512','v177']},
 'inputFiles':[{'path':str(p.resolve()),'sha256':sha(p)} for p in inputs],
 'positiveAdemRows':rows,'monomialRows':monomial_rows,
 'B7':'B_Adem + K(Z7 + d B_Adem), where dK=id+N and N(Z7+dB_Adem)=0',
 'KRecursion':'K_power=0; K_n=A_(a,n-a)+sum_j binom(n-a-j-1,a-2j) K_(n-j) Sq^j, a=leastbit(n)',
 'actualKCompletion':'retain all full actual odd-word two-bars from the established complete positive normalizer',
 'Y7':'pi_H(B7) + projected canonical P_H; both summands have boundary pi_H(Z7)',
 'projectedCanonicalHeadPolynomials':{k:sorted(v) for k,v in small.items()},
 'headTemplateSourceSha256':sha(head_path),
 'f33AfterYExtraction':sorted(f7),'fullProjectedConnectingClass':'[v32+w32]',
 'detector':'coefficient of w32 after v=t=0','detectorValue':1,
 'nonzeroInQuotientHeadTor2':True,
 'fullHeadLiftConstructed':False,
 'conditionalFiltrationGate':{'layerGroup':'Tor1(T_H)_(722-s)',
     'certifiedVanishingBandNeeded':[608,722],
     'guaranteedOldDegreesIfBandCertified':[0,114],
     'firstUnresolvedOldDegreeByThisBand':115,'correspondingScalarDegree':607},
 'scope':'Genuine quotient-head two-cycle with complete projected curvature. Full-head lift and full F33 class comparison remain open.',
 'proofSha256':sha(ROOT/'SEVEN_LAYER_HEAD_TWO_CYCLE_AND_ITS_FULL_LIFT_GATE.md'),
 'verifierSha256':sha(Path(__file__))}
p=ROOT/'SEVEN_LAYER_HEAD_TWO_CYCLE_RECIPE.json'
p.write_text(json.dumps(recipe,indent=2)+'\n')
print(json.dumps({k:v for k,v in recipe.items() if k not in ('positiveAdemRows','inputFiles','projectedCanonicalHeadPolynomials')},indent=2))
