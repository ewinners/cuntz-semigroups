#!/usr/bin/env python3
"""New bounded comparison B4 -> ko smash CP8^(H-1).

Computes only the three comparison stages needed to test the isolated
(3,15) target, not the already completed whole B4 Adams frontier.
No permanence or endpoint claim is inferred from this E2 comparison.
"""
from pathlib import Path
import ast, hashlib, importlib.util, json, sys, time
from math import comb
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[2]
DRIVER=Path(__file__).with_name('repeated_line_boundary_primary_functionals.py')
KOFILE=Path(__file__).with_name('m3_ko_torsion_protection.py')
spec=importlib.util.spec_from_file_location('m4_ko_comparison_boundary',DRIVER)
driver=importlib.util.module_from_spec(spec);sys.modules[spec.name]=driver
spec.loader.exec_module(driver)
core=driver.core; defs=driver.defs
exec(compile(ast.Module(body=[n for n in ast.parse(KOFILE.read_text()).body
                            if isinstance(n,ast.ClassDef) and n.name=='KoCohomology'],
                       type_ignores=[]),str(KOFILE),'exec'),globals())
start=time.monotonic(); TMAX=15; SMAX=3
core.configure_algebra('full',TMAX)
ko=KoCohomology()
rawB=driver.BoundaryThom(4)
B=defs.AdaptedModule(rawB,14)
rawS=driver.BoundaryThom(4)
rawS.name='Spin difference zeta4-(Hy-1)'
rawS.twist=defs.multiply(rawS.twist,{(0,j,0) for j in range(9)},rawS.limits)
S=defs.AdaptedModule(rawS,14)
assert (0,1,0) not in rawS.twist

class TwistedKo:
    def __init__(self):
        self.name='ko smash CP8^(Hy-1)'
        self.basis=sorted([(i,k) for i in range(9) for k,d in enumerate(ko.degrees)
                           if 2*i+d<=TMAX],key=lambda z:(2*z[0]+ko.degrees[z[1]],z))
        self.index={z:i for i,z in enumerate(self.basis)}
        self.degrees=[2*i+ko.degrees[k] for i,k in self.basis]
    def apply(self,n,value):
        out=0
        for p in core.bits(value):
            i,k=self.basis[p]
            for a in range(n//2+1):
                if a>i+1 or not comb(i+1,a)%2:continue
                d=n-2*a
                ai=core.AI[(d,0,0,0)]
                for ell in core.bits(ko.act(1<<k,ai)):
                    z=(i+a,ell)
                    if z in self.index:out^=1<<self.index[z]
        return out
rawC=TwistedKo(); C=defs.AdaptedModule(rawC,TMAX)
bottom=1<<S.index[rawS.index[(0,0,0)]]
columns=[]
for old in C.keep:
    i,k=rawC.basis[old]
    characteristic=S.act(bottom,ko.keep[k])
    col=0
    for j in core.bits(characteristic):
        x,y,t=rawS.basis[S.keep[j]]; monomial=(x,y+i,t)
        if monomial in rawB.index:
            target=rawB.index[monomial]
            if target in B.index:col^=1<<B.index[target]
    columns.append(col)
defs.verify_map(C,B,columns)
resB=core.resolution(B,SMAX,TMAX,'B4 comparison only')
resC=core.resolution(C,SMAX,TMAX,'twisted ko recipient')
lift=core.comparison(resC,resB,columns)
profile=defs.map_profile(resC,resB,lift,SMAX,TMAX)
frozenpath=Path(__file__).with_name('M4_CP8_BOUNDED_PRIMARY_PERMANENCE_FRONTIER.json')
frozen=json.loads(frozenpath.read_text())
# Confirm identity of every retained old B4 generator relevant to the target.
matched=0
for rec in frozen['generators']:
    s,t,j=rec['s'],rec['t'],rec['index']
    if s<=SMAX and t<=TMAX:
        assert resB[s].gens[j][0]==t
        actual=[[resB[s-1].names[k][0],list(core.MON[resB[s-1].names[k][1]])]
                for k in core.bits(resB[s].gens[j][1])]
        assert actual==rec['differential'],(s,t,j)
        matched+=1
h0=frozen['h0']['3,15']
zero=[i for i,row in enumerate(h0['rows']) if not any(row)]
assert zero==[6]
Trow=profile['3,15']['row_bitmasks'][6]
report={'scope':__doc__,'actual_recipient':'CP8^(Hy-1) smash ko',
        'actual_spin_difference_c1':'6(t-x-y)',
        'module_map':'Thom orientation of zeta4-(Hy-1), followed by projection to CP8_y',
        'tmax':TMAX,'smax':SMAX,'B_dimension':B.dim,'recipient_dimension':C.dim,
        'module_map_verified':True,'old_B_generators_matched':matched,
        'B_target_generators':[j for j,(d,_) in enumerate(resB[3].gens) if d==15],
        'isolated_target_basis_position':6,'isolated_target_recipient_image':Trow,
        'comparison_3_15':profile['3,15'],'comparison_1_14':profile['1,14'],
        'comparison_all':profile,
        'recipient_Ext':{f'{s},{t}':sum(d==t for d,_ in P.gens)
                         for s,P in enumerate(resC) for t in range(TMAX+1)
                         if any(d==t for d,_ in P.gens)},
        'spin_twist':sorted(rawS.twist),
        'cohomology_map':[{'degree':C.degrees[j],'source':[i,list(core.MON[ko.keep[k]])],
                          'target':[rawB.basis[B.keep[q]] for q in core.bits(columns[j])]}
                         for j,old in enumerate(C.keep) for i,k in [rawC.basis[old]]],
        'dependencies':[{'path':str(p.relative_to(ROOT)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
                        for p in (DRIVER,KOFILE,defs.CORE,defs.ADAPTOR,frozenpath,Path(__file__))],
        'elapsed_seconds':time.monotonic()-start}
out=ROOT/'build/auxiliary/M4_CP8_TWISTED_KO_RECIPIENT_COMPARISON.json'
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'out':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
                  'target_image':Trow,'comparison_3_15':profile['3,15'],
                  'comparison_1_14':profile['1,14'],'elapsed_seconds':report['elapsed_seconds']},indent=2))
