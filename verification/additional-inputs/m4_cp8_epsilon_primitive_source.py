#!/usr/bin/env python3
"""New degree-four primitive times epsilon comparison in M4 CP8.

Module maps are NOT asserted to be realized. The geometric Hurewicz parity
constraint is kept separate from the exact E2 product calculation.
"""
from pathlib import Path
import hashlib, importlib.util, json, sys, time
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[2]
DRIVER=Path(__file__).with_name("repeated_line_boundary_primary_functionals.py")
spec=importlib.util.spec_from_file_location('m4_epsilon_primitive_defs',DRIVER)
driver=importlib.util.module_from_spec(spec);sys.modules[spec.name]=driver
spec.loader.exec_module(driver);core=driver.core;defs=driver.defs
start=time.monotonic();TMAX=15;SMAX=3
core.configure_algebra('full',TMAX)
rawB=driver.BoundaryThom(4);B=defs.AdaptedModule(rawB,14)
class Sphere4:
    name='Sigma4 sphere cohomology';degrees=[4];dim=1
    action=[[int(a==0) for a in range(core.NA)]]
    def act(self,value,a):return value if a==0 else 0
S=Sphere4();core.verify_algebra_and_module(S)
RB=core.resolution(B,SMAX,TMAX,'B4 epsilon comparison')
RS=core.resolution(S,SMAX,TMAX,'degree-four sphere')
P0=RB[0];pgens=[j for j,(d,v) in enumerate(P0.gens) if d==4]
maps=[]
for gen in pgens:
    pos=P0.index[(gen,0)];columns=[]
    for j,d in enumerate(B.degrees):
        columns.append(int(bool(P0.lift(4,1<<j)&(1<<pos))) if d==4 else 0)
    defs.verify_map(B,S,columns)
    lifted=core.comparison(RB,RS,columns)
    profile=defs.map_profile(RB,RS,lifted,SMAX,TMAX)
    maps.append({'P0_generator':gen,'P0_support':[rawB.basis[B.keep[k]] for k in core.bits(P0.gens[gen][1])],
                 'H4_primitive_support':[rawB.basis[B.keep[k]] for k,c in enumerate(columns) if c],
                 'epsilon_image':profile['3,15'],'comparison':profile})
report={'scope':__doc__,'maps':maps,
        'geometric_parity_gate':'Integral characteristic numbers X=<x^2>, T=<t^2>, Y=<y^2> obey 2X+3(T+Y)=0 mod4 for actual H4 normal data; this does not alone determine a relation between mod2 primitive coordinates.',
        'dependencies':[{'path':str(p.relative_to(ROOT)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
                        for p in (DRIVER,defs.CORE,defs.ADAPTOR,Path(__file__))],
        'elapsed_seconds':time.monotonic()-start}
out=ROOT/"build/auxiliary/M4_CP8_EPSILON_PRIMITIVE_SOURCE_COMPARISON.json"
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'out':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
                  'maps':[{k:v for k,v in r.items() if k!='comparison'} for r in maps],
                  'elapsed_seconds':report['elapsed_seconds']},indent=2))
