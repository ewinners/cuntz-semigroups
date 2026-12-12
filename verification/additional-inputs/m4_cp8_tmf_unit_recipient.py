#!/usr/bin/env python3
"""One bounded actual unit B4 -> tmf smash B4 comparison.

H*tmf is implemented as A/(A Sq1 + A Sq2 + A Sq4), and the tensor
module uses the actual Cartan action. Only s<=3,t<=15 is resolved.
No topological differential or permanence is inferred automatically.
"""
from pathlib import Path
import hashlib, importlib.util, json, sys, time
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[2]
DRIVER=Path(__file__).with_name("repeated_line_boundary_primary_functionals.py")
spec=importlib.util.spec_from_file_location('m4_tmf_unit_defs',DRIVER)
driver=importlib.util.module_from_spec(spec);sys.modules[spec.name]=driver
spec.loader.exec_module(driver);core=driver.core;defs=driver.defs
start=time.monotonic();TMAX=15;SMAX=3
core.configure_algebra('full',TMAX)
class TmfCohomology:
    def __init__(self):
        self.name='A//A(2)';pivots={}
        for square in (1,2,4):
            g=core.AI[(square,0,0,0)]
            for a in range(core.NA):core.add_span(core.MUL[g][a],pivots)
        self.keep=[a for a in range(core.NA) if a not in pivots]
        self.index={a:j for j,a in enumerate(self.keep)}
        self.degrees=[core.AD[a] for a in self.keep];self.dim=len(self.keep)
        def reduce(v):
            for p in sorted(pivots,reverse=True):
                if v&(1<<p):v^=pivots[p]
            assert all(a in self.index for a in core.bits(v))
            return sum(1<<self.index[a] for a in core.bits(v))
        self.action=[[reduce(core.MUL[a][b]) for b in range(core.NA)] for a in self.keep]
        core.verify_algebra_and_module(self)
    def act(self,v,a):return core.xor_values(v,[row[a]for row in self.action])
H=TmfCohomology()
assert H.degrees==[0,8,12,14,15],H.degrees
rawB=driver.BoundaryThom(4);B=defs.AdaptedModule(rawB,14)
class SmashTmf:
    def __init__(self):
        self.name='tmf smash B4, actual tensor module'
        self.basis=sorted([(i,k) for i,d in enumerate(B.degrees)for k,e in enumerate(H.degrees)
                           if d+e<=TMAX],key=lambda z:(B.degrees[z[0]]+H.degrees[z[1]],z))
        self.index={z:j for j,z in enumerate(self.basis)}
        self.degrees=[B.degrees[i]+H.degrees[k]for i,k in self.basis]
    def apply(self,n,v):
        out=0
        for j in core.bits(v):
            i,k=self.basis[j]
            for a in range(n+1):
                x=B.act(1<<i,core.AI[(a,0,0,0)])
                y=H.act(1<<k,core.AI[(n-a,0,0,0)])
                for ii in core.bits(x):
                    for kk in core.bits(y):
                        z=(ii,kk)
                        if z in self.index:out^=1<<self.index[z]
        return out
rawC=SmashTmf();C=defs.AdaptedModule(rawC,TMAX)
cols=[(1<<rawC.basis[old][0]) if H.degrees[rawC.basis[old][1]]==0 else 0 for old in C.keep]
defs.verify_map(C,B,cols)
RB=core.resolution(B,SMAX,TMAX,'B4 tmf unit comparison only')
RC=core.resolution(C,SMAX,TMAX,'tmf smash B4 recipient')
lift=core.comparison(RC,RB,cols)
profile=defs.map_profile(RC,RB,lift,SMAX,TMAX)
frozenpath=Path(__file__).with_name('M4_CP8_BOUNDED_PRIMARY_PERMANENCE_FRONTIER.json')
frozen=json.loads(frozenpath.read_text());matched=0
for r in frozen['generators']:
    s,t,j=r['s'],r['t'],r['index']
    if s<=SMAX and t<=TMAX:
        actual=[[RB[s-1].names[k][0],list(core.MON[RB[s-1].names[k][1]])]
                for k in core.bits(RB[s].gens[j][1])]
        assert RB[s].gens[j][0]==t and actual==r['differential'];matched+=1
T_image=profile['3,15']['row_bitmasks'][6]
report={'scope':__doc__,'actual_map':'id_B smash (S->tmf)',
        'tmf_cohomology_degrees_through_15':H.degrees,
        'tmf_cohomology_representatives':[list(core.MON[a])for a in H.keep],
        'module_map_verified':True,'old_B_generators_matched':matched,
        'module_dimensions':{'B4':B.dim,'tmf_smash_B4':C.dim},
        'target_T_image':T_image,'comparison_3_15':profile['3,15'],
        'comparison_1_14':profile['1,14'],
        'potential_incoming_to_3_15':{'d2_source_1_14':sum(d==14 for d,v in RC[1].gens),
                                     'd3_source_0_13':sum(d==13 for d,v in RC[0].gens)},
        'recipient_Ext':{f'{s},{t}':sum(d==t for d,v in P.gens)
                         for s,P in enumerate(RC)for t in range(TMAX+1)
                         if any(d==t for d,v in P.gens)},
        'comparison_all':profile,
        'recipient_generators':[{'s':s,'t':d,'index':j,
            'differential':[[RC[s-1].names[k][0],list(core.MON[RC[s-1].names[k][1]])]
                            for k in core.bits(v)]}
            for s,P in enumerate(RC)if s>0 for j,(d,v)in enumerate(P.gens)if (s,d) in ((1,14),(3,15))],
        'dependencies':[{'path':str(p.relative_to(ROOT)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
                        for p in (DRIVER,defs.CORE,defs.ADAPTOR,frozenpath,Path(__file__))],
        'elapsed_seconds':time.monotonic()-start}
out=ROOT/"build/auxiliary/M4_CP8_TMF_UNIT_RECIPIENT_COMPARISON.json"
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'out':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
                  'T_image':T_image,'comparison_1_14':profile['1,14'],
                  'incoming':report['potential_incoming_to_3_15'],
                  'elapsed_seconds':report['elapsed_seconds']},indent=2))
