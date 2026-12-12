#!/usr/bin/env python3
"""New actual point-source map CP8^(6H-6) -> M4 CP8 pair spectrum.

Bounded full-Steenrod comparison only. It does not decide a differential.
The source is the actual point-frame Thom model, not a formal substitute.
"""
from pathlib import Path
import hashlib, importlib.util, json, sys, time
from math import comb
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[2]
DRIVER=Path(__file__).with_name("repeated_line_boundary_primary_functionals.py")
spec=importlib.util.spec_from_file_location('m4_point_comparison_defs',DRIVER)
driver=importlib.util.module_from_spec(spec);sys.modules[spec.name]=driver
spec.loader.exec_module(driver)
core=driver.core;defs=driver.defs
start=time.monotonic(); TMAX=16; SMAX=4
core.configure_algebra('full',TMAX)
rawB=driver.BoundaryThom(4);B=defs.AdaptedModule(rawB,14)
class Point:
    def __init__(self):
        self.name='CP8^(6H-6) actual point source'
        self.basis=list(range(8));self.degrees=[2*i for i in self.basis]
        self.index={i:i for i in self.basis}
    def apply(self,n,value):
        if n%2:return 0
        out=0; k=n//2
        for i in core.bits(value):
            if i+k in self.index and comb(i+6,k)%2:out^=1<<(i+k)
        return out
rawP=Point();P=defs.AdaptedModule(rawP,14)
cols=[]
for old in B.keep:
    x,y,t=rawB.basis[old]
    cols.append((1<<P.index[t]) if x==y==0 else 0)
defs.verify_map(B,P,cols)
RB=core.resolution(B,SMAX,TMAX,'B4 point comparison')
RP=core.resolution(P,SMAX,TMAX,'point source')
lifts=core.comparison(RB,RP,cols)
profile=defs.map_profile(RB,RP,lifts,SMAX,TMAX)
# First-primary relation on the actual point source.
P0,P1=RP[:2]
relation=P0.act(P0.lift(0,1),core.AI[(14,0,0,0)])
assert P0.apply(relation)==0
lift=P1.lift(14,relation)
first=[j for j,(d,v) in enumerate(P1.gens) if d==14]
primary=[int(bool(lift&(1<<P1.index[(j,0)]))) for j in first]
# Hopf generator product h1 into the only possible target.
sq2=core.AI[(2,0,0,0)]
old=[j for j,(d,v) in enumerate(RB[2].gens) if d==13]
new=[j for j,(d,v) in enumerate(RB[3].gens) if d==15]
h1=[]
for j in old:
    pos=RB[2].index.get((j,sq2))
    h1.append(sum(int(pos is not None and bool(RB[3].gens[k][1]&(1<<pos)))<<i
                  for i,k in enumerate(new)))
report={'scope':__doc__,'source':'CP8^(6H-6), truncated through degree14',
        'tmax':TMAX,'smax':SMAX,'module_map_verified':True,
        'first_point_primary':primary,'first_point_generator_indices':first,
        'comparison_1_14':profile.get('1,14'),
        'comparison_3_15':profile.get('3,15'),
        'comparison_all':profile,'point_h0':core.h0_products(RP,13),
        'point_Ext':{f'{s},{t}':sum(d==t for d,v in R.gens)
                     for s,R in enumerate(RP) for t in range(TMAX+1)
                     if any(d==t for d,v in R.gens)},
        'global_h1_2_13_to_3_15':{'source_indices':old,'target_indices':new,'row_bitmasks':h1},
        'dependencies':[{'path':str(p.relative_to(ROOT)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
                        for p in (DRIVER,defs.CORE,defs.ADAPTOR,Path(__file__))],
        'elapsed_seconds':time.monotonic()-start}
out=ROOT/"build/auxiliary/M4_CP8_ACTUAL_POINT_SOURCE_COMPARISON.json"
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'out':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
                  'first_primary':primary,'comparison_1_14':profile.get('1,14'),
                  'comparison_3_15':profile.get('3,15'),'target_h1':h1,
                  'elapsed_seconds':report['elapsed_seconds']},indent=2))
