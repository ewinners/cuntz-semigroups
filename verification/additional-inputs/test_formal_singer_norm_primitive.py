#!/usr/bin/env python3
"""Test one formal invariant primitive's positivity; no Ext elimination."""
from pathlib import Path
from math import comb
import sys,json,hashlib
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from surface_first_extension_adem_constraints import SurfaceThomModule,polynomials
from first_extension_adem_constraints import mult,mono
ROOT=HERE.parent
records=[]
for weights in ((4,10),(4,18)):
    module=SurfaceThomModule(weights,0)
    n=module.length;r=module.top-2
    one={mono(n,{})};p=polynomials(module)['primary_y1'];E={0:one}
    for index,half in [(0,1)]+[(i+1,m//2) for i,m in enumerate(weights)]:
        q=set();h=0
        while (1<<(h+1))-2<=module.top:
            exponent=(1<<(h+1))-2
            q^={mono(n,{index:a,n-1:exponent-a})
                for a in range(exponent+1)
                if comb(exponent,a)&1 and a<=module.limits[index]
                and exponent-a<=module.limits[-1]}
            h+=1
        for bit in range(half.bit_length()):
            if not ((half>>bit)&1):continue
            power=1<<bit
            qp={tuple(power*a for a in z) for z in q
                if sum(z)*power<=module.top
                and all(a*power<=cap for a,cap in zip(z,module.limits))}
            for k,value in list(E.items()):
                E[k+power]=E.get(k+power,set())^mult(value,qp,module.limits,module.top)
    bad=[]
    for ell in range(r//2+1):
        polynomial=mult(p,E.get(ell,set())^E.get(ell+1,set()),module.limits,module.top)
        above=sorted((z for z in polynomial if sum(z)>r-ell),key=lambda z:(sum(z),z))
        if above:
            bad.append({'v_exponent':ell,'degree_bound':r-ell,'violating_terms':len(above),
                        'first_terms':above[:5]})
    records.append({'weights':weights,'cutoff':module.top,'positive_in_Gamma2':not bad,
                    'violations':bad})
report={'scope':__doc__,'candidate':'F=y*c1/c0*product(c1+a_omega^2)^(multiplicity/2)*U',
        'test':'After inverse Sq_(u^-1), the coefficient of v^ell is u^(r-ell)*p(u^-1)*(E_ell+E_(ell+1)); positive Gamma2 requires no negative u powers.',
        'records':records,
        'dependencies':[{'path':str(p.relative_to(ROOT)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
                        for p in (Path(__file__),HERE/'surface_first_extension_adem_constraints.py',HERE/'first_extension_adem_constraints.py')]}
out=ROOT/'research/general_multiplicity/FORMAL_SINGER_NORM_PRIMITIVE_POSITIVITY_FAILURE.json'
out.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'path':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
                  'summaries':[{'weights':q['weights'],'positive':q['positive_in_Gamma2'],
                                'first_violation':q['violations'][0]}for q in records]},indent=2))
