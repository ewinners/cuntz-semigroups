#!/usr/bin/env python3
"""M1 CP4 frame Hopf relator and actual Thom-Gysin module comparison.

This is a bounded algebra certificate. The necessary geometric frame-lifting
condition and its normalization are proved separately, not by this program.
"""
from pathlib import Path
import contextlib,hashlib,io,json
ROOT=Path(__file__).resolve().parents[2]
driver=Path(__file__).with_name('m1_cp4_stable_overmodel_primary.py')
ns={'__file__':str(driver),'__name__':'m1_cp4_frame_definitions'}
exec(driver.read_text().split('started = time.monotonic()')[0],ns)
core=ns['core']
rawB=ns['Thom'](True)
B=ns['AdaptedModule'](rawB,12)

class ShiftedFrameThom(ns['Thom']):
    def __init__(self):
        self.name='Sigma2 of the rank-four frame Thom spectrum'
        self.basis=sorted([(i,j,k) for i in range(6) for j in range(5)
                           for k in range(6) if i+j+k<=5],key=lambda z:(sum(z),z))
        self.index={z:i for i,z in enumerate(self.basis)}
        self.degrees=[2+2*sum(z) for z in self.basis]
        self.twist=ns['mul'](rawB.twist,{(0,0,0),(0,0,1)})

rawC=ShiftedFrameThom()
C=ns['AdaptedModule'](rawC,12)
with contextlib.redirect_stdout(io.StringIO()):
    RB=core.resolution(B,2,14,'M1 stable pair')
    RC=core.resolution(C,2,14,'M1 suspended frame')
columns=[1<<B.index[rawB.index[(rawC.basis[j][0],rawC.basis[j][1],rawC.basis[j][2]+1)]]
         for j in C.keep]
ns['verify_map'](C,B,columns)
comparison=core.comparison(RC,RB,columns)
profile=ns['map_profile'](RC,RB,comparison,2,14)
base_terms=[(10,(0,0,0)),(8,(0,1,0)),(6,(2,0,0)),(6,(0,2,0)),
            (4,(2,1,0)),(2,(2,2,0))]
def functional(raw,module,res,terms):
    P0,P1=res[:2];rel=0
    for sq,mon in terms:
        val=1<<module.index[raw.index[mon]]
        rel^=P0.act(P0.lift(12-sq,val),core.AI[(sq,0,0,0)])
    assert P0.apply(rel)==0
    witness=P1.lift(12,rel)
    gens=[j for j,(d,_) in enumerate(P1.gens) if d==12]
    row=[int(bool(witness&(1<<P1.index[(j,0)]))) for j in gens]
    return {'first_generator_indices':gens,'row':row,'relation_image_zero':True}
frame=functional(rawC,C,RC,base_terms)
pulled_terms=[(sq,(a,b,c+1)) for sq,(a,b,c) in base_terms]
pulled=functional(rawB,B,RB,pulled_terms)
primary=ns['primary_relations'](rawB,B,RB)
assert pulled['row']==primary['y2']['first_row']==[1,0,0]
report={'scope':__doc__,'frame_twist':'(1+t)*w(B)',
        'gysin_cohomology_map':'u_C -> t U_B; monomials unchanged',
        'module_map_verified':True,'frame_relator_terms':base_terms,
        'pulled_relator_terms':pulled_terms,'frame_functional':frame,
        'pair_functional':pulled,'pair_primary':primary,
        'pair_to_frame_first_map':profile.get('1,12'),
        'frame_necessary_functional_equals_y2_primary':True,
        'dependencies':[{'path':str(p.relative_to(ROOT)),
                         'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
                        for p in (driver,Path(__file__),
                        Path(__file__).with_name('M1_CP4_STABLE_OVERMODEL_PRIMARY_FRONTIER.json'))]}
out=ROOT/'build/auxiliary/M1_CP4_FRAME_HOPF_NECESSARY_CONDITION.json'
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'path':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
                  'frame':frame,'pair':pulled,'first_map':profile.get('1,12')},indent=2))
