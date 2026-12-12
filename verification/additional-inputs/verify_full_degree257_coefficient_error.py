#!/usr/bin/env python3
"""Preserve the full coefficient error of Y257 multiplied by literal f33.

This is a scoped failed seed, not a nonexistence theorem for mixed corrections.
"""
from pathlib import Path
import gzip, hashlib, importlib.util, json, time

ROOT=Path(__file__).resolve().parent
WORK=ROOT.parents[1]
PATH=ROOT/'second_euler_residual_replay.py'
spec=importlib.util.spec_from_file_location('old_factored',PATH)
old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)

def main():
    started=time.time()
    source=ROOT/'APPEND88_LITERAL_PRIMARY_AND_CONNECTING_CERTIFICATE.json.gz'
    q=json.load(gzip.open(source,'rt'))
    f33={tuple(m) for m in q['f33VT']}
    p33={m for m in f33 if not m[4] and not m[5]}
    assert len(p33)==4 and all(sum(m)==33 for m in p33)
    # r256 v176 = t256 v176 in the head because v432=0.
    M={m[:4]+(176,256) for m in p33}
    module=old.OldFactored((4,18,96,88),722)
    errors={}
    for outer,inner in ((256,1),(2,255),(1,256)):
        out=set()
        for m in M:out.symmetric_difference_update(module.sq(inner,m))
        out={m for m in out if m[5]<512}
        errors[outer]=out
        print(json.dumps({'outer':outer,'inner':inner,'terms':len(out),
                          'seconds':time.time()-started}),flush=True)
    witness=(0,2,0,32,176,256)
    assert witness in errors[256]
    # Independent Sq1 replay: ordinary derivation plus z+w+v.
    direct=set()
    for m in M:
        for i,e in enumerate(m):
            if e&1:
                a=list(m);a[i]+=1
                if all(a[j]<c for j,c in enumerate((6,10,37,193,177,512))):old.flip(direct,tuple(a))
        for i in (2,3,4):
            a=list(m);a[i]+=1
            if all(a[j]<c for j,c in enumerate((6,10,37,193,177,512))):old.flip(direct,tuple(a))
    assert direct==errors[256]
    out={'schema':'gp-full-degree257-seed-coefficient-error-v1',
         'D':722,'inputF33Source':source.name,'inputF33Terms':len(f33),
         'survivingP33':[list(m) for m in sorted(p33)],
         'coefficientM':[list(m) for m in sorted(M)],
         'halfOperationPairs':[[2,255],[256,1],[1,256]],
         'actualOperationPairs':[[4,510],[512,2],[2,512],[513,1]],
         'multiplicationFacesCancel':True,
         'coefficientErrorByHalfOuter':{str(a):[list(m) for m in sorted(ms)] for a,ms in errors.items()},
         'coefficientErrorCounts':{str(a):len(ms) for a,ms in errors.items()},
         'nonzeroWitness':{'halfOuter':256,'actualOuter':512,'monomial':list(witness)},
         'independentSq1ReplayPassed':True,'rawFullCandidateIsCycle':False,
         'seconds':time.time()-started,
         'sourceSha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         'scope':'The scalar Y257 is closed, but multiplying it by literal f33 gives this nonzero full-head one-boundary. Mixed two-bars may still cancel it; no obstruction to all such corrections is asserted.'}
    dest=WORK/'build/auxiliary/FULL_DEGREE257_COEFFICIENT_ERROR.json.gz'
    dest.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(dest,'wt') as f:json.dump(out,f,separators=(',',':'));f.write('\n')
    print(json.dumps({'path':str(dest),'bytes':dest.stat().st_size,
                      'counts':out['coefficientErrorCounts']}),flush=True)

if __name__=='__main__':main()
