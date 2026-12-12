#!/usr/bin/env python3
"""Independent full-actual replay of scalar Theta surjectivity through F33."""
from pathlib import Path
import gzip, hashlib, json, time
from scalar_theta import action, bits, Coinvariants, Curvature
from verify_scalar_theta_cycles import Compiler, direct_action

ROOT=Path(__file__).resolve().parent

def insert(x,piv):
    while x:
        p=x.bit_length()-1
        if p in piv:x^=piv[p]
        else:piv[p]=x;return True
    return False

def main():
    start=time.time();records=[];matrix_checks=0;bar_checks=0
    for f in range(34):
        F=Coinvariants(f);hitbasis={}
        for a in (1,2,4,8,16,32):
            if a>f:continue
            for j in range(f-a+1):
                col=direct_action(a,f-a,j,88,0,f+1,f+1)
                assert col==action(a,f-a,j,88,0,f+1,f+1)
                insert(col,hitbasis);matrix_checks+=1
        assert f+1-len(hitbasis)==F.dimension
        if not F.dimension:
            records.append({'f':f,'coinvariantDimension':0,'surjectivityProved':True,'cycles':[]})
            continue
        D=689+f;T=Curvature(D);cc=Compiler(D)
        producer_path=ROOT/f'SCALAR_THETA_D{D}_RECEIPT.json'
        producer=json.loads(producer_path.read_text())
        assert producer['scalarCurvatureSurjectiveProved']
        image={};cycles=[]
        for item in producer['foundChainCurvatures']:
            rows=[tuple(r) for r in item['initialCompleteAdemRows']+item['completionBasisRows']]
            program=set()
            for row in rows:program.symmetric_difference_update(cc.compiled_program(row))
            half=cc.expand(program);actual=cc.expand(program,True)
            dh,nh=cc.replay(half);da,na=cc.replay(actual,True)
            assert not dh and not da
            bar_checks+=nh+na
            theta=0
            for a,b,j in half:
                first=direct_action(b,D-a-b,j,600,1201,600,1201)>>512
                term=0
                for k in bits(first):term^=direct_action(a,D-a-512,k,88,177,88,1201)
                term&=(1<<(f+1))-1
                assert term==T.raw(a,b,j)
                theta^=term
            actual_theta=0
            for a,b,j in actual:
                if not (a&1 or b&1):actual_theta^=T.raw(a//2,b//2,j)
            assert actual_theta==theta
            assert list(bits(theta))==item['curvatureRExponents']
            remainder,w=F.reduce(theta)
            assert insert(remainder,image)
            # Replay the saved hit equality by direct convolution.
            replay=remainder
            for i in bits(w):
                a,j=F.rows[i]
                replay^=direct_action(a,f-a,j,88,0,f+1,f+1)
            assert replay==theta
            cycles.append({'completeAdemProgram':[list(r) for r in sorted(program)],
                           'halfTwoBars':[list(r) for r in sorted(half)],
                           'actualTwoBars':[list(r) for r in sorted(actual)],
                           'halfBarCount':len(half),'actualBarCount':len(actual),
                           'actualOddInnerCount':sum(b&1 for a,b,j in actual),
                           'curvatureRExponents':list(bits(theta)),
                           'coinvariantRExponents':list(bits(remainder)),
                           'positiveHitCorrectionRows':[F.rows[i] for i in bits(w)]})
        assert len(image)==F.dimension
        records.append({'f':f,'D':D,'coinvariantDimension':F.dimension,
                        'surjectivityProved':True,'cycles':cycles,
                        'producerReceiptSha256':hashlib.sha256(producer_path.read_bytes()).hexdigest()})
        print(json.dumps({'f':f,'dimension':F.dimension,
                          'halfBars':sum(c['halfBarCount'] for c in cycles),
                          'actualBars':sum(c['actualBarCount'] for c in cycles),
                          'seconds':time.time()-start}),flush=True)
    result={'schema':'gp-scalar-theta-surjectivity-band-full-actual-v1',
            'allChecksPassed':True,'targetDegrees':[0,33],
            'positiveHitColumnsIndependentlyChecked':matrix_checks,
            'coefficientFaceActionsIndependentlyChecked':bar_checks,
            'surjectivityProvedInEveryDegree':True,'records':records,
            'sourceSha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'actionReplaySha256':hashlib.sha256((ROOT/'verify_scalar_theta_cycles.py').read_bytes()).hexdigest(),
            'seconds':time.time()-start,
            'scope':'Complete scalar diagonal Theta surjectivity in F degrees 0 through33, with actual corrected two-cycles. Full old-variable coefficient actions introduce separate cycle-lifting errors; scalar surjectivity does not settle their closure or the literal full F33 target.'}
    path=ROOT/'SCALAR_THETA_SURJECTIVITY_THROUGH_F33.json.gz'
    with gzip.open(path,'wt') as f:json.dump(result,f,separators=(',',':'));f.write('\n')
    summary={k:v for k,v in result.items() if k!='records'}
    summary['nonzeroCoinvariantDegrees']={str(r['f']):r['coinvariantDimension'] for r in records if r['coinvariantDimension']}
    summary['totalIndependentCurvatureClasses']=sum(r['coinvariantDimension'] for r in records)
    summary['totalHalfBars']=sum(c['halfBarCount'] for r in records for c in r['cycles'])
    summary['totalActualBars']=sum(c['actualBarCount'] for r in records for c in r['cycles'])
    summary['certificateSha256']=hashlib.sha256(path.read_bytes()).hexdigest()
    summary['certificateBytes']=path.stat().st_size
    (ROOT/'SCALAR_THETA_SURJECTIVITY_SUMMARY.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2),flush=True)

if __name__=='__main__':main()
