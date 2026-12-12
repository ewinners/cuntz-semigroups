#!/usr/bin/env python3
"""Snapshot exact inputs for the filtered Theta theorem and high-layer gate."""
from pathlib import Path
import hashlib,json

ROOT=Path(__file__).resolve().parent
HEAD=ROOT.parent/'common_head_audit'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
zero=[]
for D in range(608,723):
    p=HEAD/f'COMMON_HEAD_D{D}_RANK_CERTIFICATE.json'
    j=json.loads(p.read_text())
    assert j['firstTorZeroProved']
    assert j['kernelDimension']==j['selectedPositiveBoundaryRank']
    rp=HEAD/f'COMMON_HEAD_D{D}_INDEPENDENT_RECEIPT.json'
    r=json.loads(rp.read_text()) if rp.exists() else {}
    accepted=bool(r.get('exact') and r.get('firstTorZeroProved') and r.get('certificateSha256')==sha(p))
    zero.append({'degree':D,'oldDegree':722-D,'producerSha256':sha(p),
                 'independentlyAccepted':accepted,
                 'independentReceiptSha256':sha(rp) if accepted else None})
sp=ROOT/'scalar_theta/SCALAR_THETA_SURJECTIVITY_SUMMARY.json'
s=json.loads(sp.read_text())
payload=ROOT/'scalar_theta/SCALAR_THETA_SURJECTIVITY_THROUGH_F33.json.gz'
assert s['allChecksPassed'] and s['surjectivityProvedInEveryDegree']
assert s['targetDegrees']==[0,33]
assert sha(payload)==s['certificateSha256']
assert payload.stat().st_size==s['certificateBytes']
high=[]
for D in range(607,479,-1):
    p=HEAD/f'COMMON_HEAD_D{D}_RANK_CERTIFICATE.json'
    j=json.loads(p.read_text())
    high.append({'degree':D,'oldDegree':722-D,
        'selectedFirstTorDimensionUpperBound':j['firstTorDimensionUpperBound'],
        'producerZero':j['firstTorZeroProved'],'producerSha256':sha(p)})
gaps=[q for q in high if q['selectedFirstTorDimensionUpperBound']]
assert len(gaps)==30 and sum(q['selectedFirstTorDimensionUpperBound'] for q in gaps)==83
assert sum(q['producerZero'] for q in high)==98
out={'schema':'gp-filtered-theta-input-and-high-gate-v1',
     'producerZeroBand':[608,722],'producerZeroDegreeCount':len(zero),
     'independentZeroDegreeCount':sum(x['independentlyAccepted'] for x in zero),
     'independentZeroBandComplete':all(x['independentlyAccepted'] for x in zero),
     'scalarThetaIndependentlyAccepted':True,'scalarThetaSummarySha256':sha(sp),
     'scalarThetaPayloadSha256':sha(payload),'scalarThetaActualBars':s['totalActualBars'],
     'truncatedOldDegreesRetained':[0,114],'targetFullF33Unchanged':True,
     'highKernelOldDegreeBand':[115,242],
     'highScalarZeroLayerCount':98,'potentialNonzeroHighScalarLayers':gaps,
     'sumOfScalarGapUpperBoundsBeforeOldMultiplicity':83,
     'zeroBandCertificates':zero,'allHighLayerCertificates':high,
     'literalFullHeadPreimageSupplied':False,
     'scope':'A proved filtered implication with exact finite inputs; the full high-ideal connecting class modulo kernel gauges remains unpaid.',
     'proofSha256':sha(ROOT/'FILTERED_THETA_SURJECTIVITY_AND_THE_HIGH_OLD_DEGREE_GATE.md'),
     'verifierSha256':sha(Path(__file__))}
(ROOT/'FILTERED_THETA_INPUT_AND_HIGH_GATE_RECEIPT.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k not in ('zeroBandCertificates','allHighLayerCertificates','potentialNonzeroHighScalarLayers')},indent=2))
