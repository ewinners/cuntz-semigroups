#!/usr/bin/env python3
"""Exact first-extension characters for a distinct-line surface boundary.

Uses the direct power-square/Adem extension engine. The affine origin is the
ordered CP1 in the single enlarged factor, with characteristic a^2 zero.
Only formal first-extension characters are computed, never permanence.
"""
from pathlib import Path
from itertools import product
from math import comb
import argparse, hashlib, json, time
from first_extension_adem_constraints import RealThomModule, FirstExtension, mult, mono, bits

ROOT=Path(__file__).resolve().parents[2]


class SurfaceThomModule(RealThomModule):
    def __init__(self,weights,enlarged):
        self.weights=tuple(weights); self.m=sum(weights); self.top=self.m+4
        self.length=len(weights)+2; self.enlarged=enlarged
        self.dimensions=tuple(2*m+int(i==enlarged) for i,m in enumerate(weights))
        self.limits=(5,)+self.dimensions+(self.m+4,)
        self.basis=sorted((z for z in product(*(range(min(l,self.top)+1) for l in self.limits))
                           if sum(z)<=self.top),key=lambda z:(sum(z),z))
        self.index={z:i for i,z in enumerate(self.basis)}
        self.degrees=[sum(z) for z in self.basis]
        self.by_degree={d:[i for i,e in enumerate(self.degrees) if e==d]
                        for d in range(self.top+1)}
        q=self.length;t=q-1
        twist={mono(q,{}),mono(q,{t:2}),mono(q,{0:2,t:2}),mono(q,{0:4})}
        for i,(m,d) in enumerate(zip(weights,self.dimensions),1):
            num={mono(q,{i:a,t:b}) for a in range(m+1) for b in range(m+1-a)
                 if comb(m,a)*comb(m-a,b)%2}
            inv={mono(q,{i:j}) for j in range(min(d,self.top)+1) if comb(d+j,j)%2}
            twist=mult(mult(twist,num,self.limits,self.top),inv,self.limits,self.top)
        self.twist=twist
        self.twist_by_degree={d:tuple(z for z in twist if sum(z)==d)
                              for d in range(self.top+1)}


def polynomials(module):
    q=module.length
    wu={mono(q,{}),mono(q,{0:2})}
    for i,d in enumerate(module.dimensions,1):
        vy={mono(q,{i:j}) for j in range(d//2+1) if comb(d-j,j)%2}
        wu=mult(wu,vy,module.limits,module.top)
    result={'characteristic_a_squared':wu}
    for i,label in enumerate(('x',)+tuple('y'+str(j+1) for j in range(len(module.weights)))):
        inverse={mono(q,{i:1<<j}) for j in range(module.top.bit_length())
                 if 1<<j<=module.limits[i]}
        result['primary_'+label]=mult(wu,inverse,module.limits,module.top)
    return result


def evaluate(extension,polynomial):
    module=extension.module;f=0;image=0;terms=[]
    for z in sorted(polynomial):
        sq=module.top-sum(z)
        if sq<0:continue
        assert sq>0,'A zero-square term requires a specified lift; do not silently discard it.'
        j=module.index[z]
        f ^= extension.functional_column(sq,j)
        image ^= module.square_column(sq,j)
        terms.append({'Sq':sq,'monomial':z})
    assert not image,'The proposed transpose must be a zero relation.'
    residual,witness=extension.reduce(f)
    return {'relation_image_zero':True,'all_square_indices_positive':True,'terms':terms,
            'functional_mask_hex':hex(f),'residual_mask_hex':hex(residual),
            'identically_zero':not residual},f,residual


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--weights',required=True)
    ap.add_argument('--enlarged',type=int,required=True,help='One-based index among line factors.')
    args=ap.parse_args();weights=tuple(map(int,args.weights.split(',')));enlarged=args.enlarged-1
    assert weights and all(m>0 and m%2==0 for m in weights)
    assert 0<=enlarged<len(weights)
    start=time.monotonic();module=SurfaceThomModule(weights,enlarged)
    print(json.dumps({'stage':'module','weights':weights,'enlarged':args.enlarged,
                      'dimension':len(module.basis),'half_degree':module.top,
                      'twist_terms':len(module.twist)}),flush=True)
    extension=FirstExtension(module);extension.impose_adem()
    print(json.dumps({'stage':'constraints','variables':len(extension.variables),
                      'relations_checked':extension.constraint_count,
                      'rank':len(extension.pivots)}),flush=True)
    gauge=extension.gauge_rank()
    values={};functionals={};residuals={}
    for name,polynomial in polynomials(module).items():
        values[name],functionals[name],residuals[name]=evaluate(extension,polynomial)
    labels=list(values);origin=[int(name=='primary_y'+str(args.enlarged)) for name in labels]
    dependencies=[];obstructions=[]
    for mask in range(1,1<<len(labels)):
        row=0;affine=0;f=0
        for k in bits(mask):
            row ^= residuals[labels[k]];affine ^= origin[k];f ^= functionals[labels[k]]
        remainder,witness=extension.reduce(f)
        if remainder:continue
        check=0;certificate=[]
        for k in bits(witness):
            a,b,j=extension.constraint_meta[k]
            term=extension.functional(a,module.square_column(b,j))
            for t in range(a//2+1):
                if comb(b-1-t,a-2*t)%2:
                    term ^= extension.functional(a+b-t,module.square_column(t,j))
            check ^= term
            certificate.append({'a':a,'b':b,'monomial':module.basis[j]})
        assert check==f
        record={'character_labels':[labels[k] for k in bits(mask)],'origin_value':affine,
                'adem_witness':certificate}
        dependencies.append(record)
        if affine:obstructions.append(record)
    report={'scope':__doc__,'weights':weights,'enlarged_factor_one_based':args.enlarged,
            'base_dimensions':[5]+list(module.dimensions),'halved_degree':module.top,
            'original_degree':2*module.top,'module_dimension':len(module.basis),
            'twist':sorted(module.twist),'extension_variables':len(extension.variables),
            'adem_relations_checked':extension.constraint_count,
            'constraint_rank':len(extension.pivots),'gauge_rank':gauge,
            'Ext1_dimension':len(extension.variables)-len(extension.pivots)-gauge,
            'labels':labels,'ordered_origin':origin,'characters':values,
            'linear_dependencies':dependencies,'affine_obstruction_certificates':obstructions,
            'formal_simultaneous_vanishing_possible':not obstructions,
            'variables':[{'Sq':sq,'monomial':module.basis[j]} for sq,j in extension.variables],
            'dependencies':[{'path':str(p.relative_to(ROOT)),
                             'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
                            for p in (Path(__file__).resolve(),Path(__file__).resolve().with_name('first_extension_adem_constraints.py'))],
            'elapsed_seconds':time.monotonic()-start}
    out=ROOT/'build/auxiliary'/('SURFACE_ADEM_EXTENSION_'+'_'.join(map(str,weights))+'_EXTRA_'+str(args.enlarged)+'.json')
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'path':str(out),'sha256':hashlib.sha256(out.read_bytes()).hexdigest(),
                      'elapsed_seconds':report['elapsed_seconds'],'Ext1_dimension':report['Ext1_dimension'],
                      'zero_characters':[k for k,v in values.items() if v['identically_zero']],
                      'dependencies':[{k:v for k,v in d.items() if k!='adem_witness'} for d in dependencies],
                      'formal_simultaneous_vanishing_possible':not obstructions},indent=2),flush=True)


if __name__=='__main__':main()
